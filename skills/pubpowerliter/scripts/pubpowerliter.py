#!/usr/bin/env python3
"""Resolve publication metadata and safely prepare, ingest, fetch, or audit archives."""

from __future__ import annotations

import argparse
import hashlib
import html
import ipaddress
import json
import re
import shutil
import sys
import tarfile
import tempfile
import time
import urllib.error
import urllib.parse
import urllib.request
import zipfile
from datetime import date
from html.parser import HTMLParser
from pathlib import Path
from xml.etree import ElementTree as ET


USER_AGENT = "Pubpowerliter/1.0 (Codex scholarly archive helper)"
WINDOWS = sys.platform == "win32"
WINDOWS_MAX = 200_000_000
HTML_TYPES = {"text/html", "application/xhtml+xml"}
SECRET = re.compile(
    r"(?:^|[\s/?&;#,:._-])(?:user(?:[_-]?(?:name|id))?|account|login|pass(?:word|wd|code)?|pwd|secret|"
    r"(?:access|refresh|id|auth|security|session)?[_-]?token|api[_-]?key|key|authorization|"
    r"auth|cookies?|(?:[jp]?session|phpsess|sid)(?:[_-]?id)?|sig(?:nature)?|signed|"
    r"credentials?|policy|key-pair-id|awsaccesskeyid|x-amz-\w+|x-goog-\w+|samlresponse|ticket|"
    r"账号|密码)\s*[:=]|[?&#;]code=|(?:^|\s)bearer\s+\S+|^basic\s+[\w+/]+=*$|https?://[^/?#\s]*@",
    re.I,
)
RAW_FILE = re.compile(
    r"\.(?:fastq|fq|[cs]?bcl|bam|cram|sam|sra|fast5|pod5|h5ad|h5mu|loom|idat|cel|"
    r"vcf|bcf|mzml|mzxml|wiff|raw|mtx)(?:\W|$)|(?:raw|filtered)_feature_bc_matrix|"
    r"(?:barcodes|features)\.tsv|(?:^|[/\\_])(?:SRR|ERR|DRR)\d+(?:[./?]|$)", re.I,
)
DOI_RE = re.compile(r"10\.\d{4,9}/[-._;()/:A-Z0-9]+", re.I)
PMID_RE = re.compile(r"(?:pubmed(?:\.ncbi\.nlm\.nih\.gov)?[/:]|pmid\s*[:=]?\s*)(\d{6,9})", re.I)
ZIP_OFFICE = {".zip", ".xlsx", ".docx", ".pptx", ".ods", ".odt", ".odp"}
COMPOUND = {".tar.gz", ".tgz", ".tar.bz2", ".tar.xz"}
CATEGORIES = {
    "fulltext": "正式全文_",
    "oa-fulltext": "全文_开放获取版本_",
    "accepted": "全文_作者接受稿_",
    "supplement": "补充材料_",
    "table": "附表_",
    "figure": "附图_",
    "code": "代码_",
    "data": "数据_",
    "correction": "更正_",
    "preprint": "预印本_",
}


class SafetyError(ValueError):
    """Only fixed, non-sensitive messages are suitable for CLI output."""


def decoded(value: str) -> str:
    return urllib.parse.unquote(urllib.parse.unquote(html.unescape(value)))


def check_public(value: str, *, url: bool = False) -> None:
    text = decoded(value)
    if SECRET.search(text) or re.search(r"[\x00-\x1f]|(?:^|\s)\S+@\S+\.\S+|^(?:[A-Z]:[\\/]|\\\\|file:)", text, re.I):
        raise SafetyError("Use only public bibliographic inputs without credentials or signed links.")
    if url or re.match(r"^\w+://", text):
        try:
            parts = urllib.parse.urlsplit(value)
            host = (parts.hostname or "").lower().rstrip(".")
            allowed = parts.scheme in {"http", "https"} and parts.username is None
            if host and (":" in host or re.fullmatch(r"[0-9.]+", host)):
                allowed = allowed and ipaddress.ip_address(host).is_global
            else:
                allowed = allowed and "." in host and "%" not in host
        except ValueError:
            raise SafetyError("Only public HTTP(S) URLs are supported.") from None
        if not allowed or host.endswith((".localhost", ".local", ".internal")) or "\\" in text:
            raise SafetyError("Only public HTTP(S) URLs are supported.")


def public_link(url: str) -> bool:
    try:
        check_public(url, url=True)
        return True
    except SafetyError:
        return False


def check_filename(value: str) -> None:
    if WINDOWS and RAW_FILE.search(decoded(value)):
        raise SafetyError("Raw omics files must not be transferred through Windows.")


class PublicRedirect(urllib.request.HTTPRedirectHandler):
    def redirect_request(self, req, fp, code, msg, headers, newurl):
        if req.get_method() != "HEAD":
            raise SafetyError("Unexpected GET redirect. Check the public URL again.")
        check_public(newurl, url=True)
        check_filename(newurl)
        headers = {k: v for k, v in req.headers.items() if k.lower() in {"user-agent", "accept", "accept-encoding"}}
        return urllib.request.Request(newurl, headers=headers, method="HEAD")


def http_open(url: str, *, accept: str = "*/*", tries: int = 3, method: str = "GET"):
    check_public(url, url=True)
    headers = {"User-Agent": USER_AGENT, "Accept": accept, "Accept-Encoding": "identity"}
    opener = urllib.request.build_opener(PublicRedirect())
    for attempt in range(tries):
        try:
            return opener.open(urllib.request.Request(url, headers=headers, method=method), timeout=90)
        except urllib.error.HTTPError as exc:
            exc.close()
            raise SafetyError(f"Public endpoint returned HTTP {exc.code}.") from None
        except (urllib.error.URLError, TimeoutError):
            if attempt + 1 == tries:
                raise SafetyError("Public endpoint unavailable.") from None
            time.sleep(2**attempt)


def get_bytes(url: str, *, accept: str = "application/xml,text/xml", limit: int = 25 * 1024 * 1024) -> bytes:
    """Small bibliographic API responses only. Arbitrary pages use checked_source."""
    with http_open(url, accept=accept) as response:
        if response.headers.get_content_type() not in accept.split(","):
            raise SafetyError("Unexpected metadata response type.")
        return response.read(limit)


def source_info(response, limit: int, *, webpage: bool) -> tuple[str, int, str]:
    url, headers = response.geturl(), response.headers
    check_public(url, url=True)
    check_filename(url)
    check_filename(headers.get_filename() or "")
    sizes = headers.get_all("Content-Length", [])
    if (response.status != 200 or len(sizes) != 1 or not re.fullmatch(r"[0-9]+", sizes[0])
            or headers.get("Transfer-Encoding") or headers.get("Content-Range")
            or headers.get("Content-Encoding", "identity").lower() != "identity"):
        raise SafetyError("Source must provide one exact unencoded file size before transfer.")
    size, mime = int(sizes[0]), headers.get_content_type()
    if not 0 < size <= (min(limit, WINDOWS_MAX) if WINDOWS else limit):
        raise SafetyError("Source size is outside the permitted byte limit.")
    if webpage and (mime not in HTML_TYPES or headers.get_content_disposition() == "attachment"):
        raise SafetyError("URL resolution requires a public HTML page.")
    return url, size, mime


def checked_source(url: str, limit: int, *, webpage: bool = False):
    check_filename(url)
    accept = "text/html,application/xhtml+xml" if webpage else "*/*"
    with http_open(url, method="HEAD", accept=accept) as head:
        expected = source_info(head, limit, webpage=webpage)
    response = http_open(expected[0], accept=accept)
    try:
        if source_info(response, limit, webpage=webpage) != expected:
            raise SafetyError("Source changed after size verification.")
    except Exception:
        response.close()
        raise
    return response, expected[1]


def get_json(url: str) -> dict:
    return json.loads(get_bytes(url, accept="application/json"))


def esearch(term: str, limit: int) -> list[str]:
    query = urllib.parse.urlencode({"db": "pubmed", "term": term, "retmode": "json", "retmax": limit})
    return get_json("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?" + query)["esearchresult"]["idlist"]


def efetch(pmids: list[str]) -> ET.Element:
    query = urllib.parse.urlencode({"db": "pubmed", "id": ",".join(pmids), "retmode": "xml"})
    return ET.fromstring(get_bytes("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?" + query))


def node_text(node: ET.Element | None) -> str:
    return " ".join("".join(node.itertext()).split()) if node is not None else ""


def publication_year(article: ET.Element) -> int | None:
    candidates = [
        node_text(article.find("./ArticleDate/Year")),
        node_text(article.find("./Journal/JournalIssue/PubDate/Year")),
        node_text(article.find("./Journal/JournalIssue/PubDate/MedlineDate")),
    ]
    for value in candidates:
        match = re.search(r"(?:19|20)\d{2}", value)
        if match:
            return int(match.group())
    return None


def parse_pubmed(root: ET.Element) -> list[dict]:
    records = []
    for item in root.findall("PubmedArticle"):
        citation = item.find("MedlineCitation")
        article = citation.find("Article") if citation is not None else None
        if article is None:
            continue
        ids = {
            node.attrib.get("IdType", ""): node_text(node)
            for node in item.findall("./PubmedData/ArticleIdList/ArticleId")
        }
        authors = []
        for author in article.findall("./AuthorList/Author"):
            name = " ".join(filter(None, [node_text(author.find("ForeName")), node_text(author.find("LastName"))]))
            if name:
                authors.append(name)
        records.append(
            {
                "pmid": node_text(citation.find("PMID")),
                "pmcid": ids.get("pmc", ""),
                "doi": ids.get("doi", "").lower(),
                "title": node_text(article.find("ArticleTitle")),
                "journal": node_text(article.find("./Journal/ISOAbbreviation"))
                or node_text(article.find("./Journal/Title")),
                "year": publication_year(article),
                "authors": authors,
                "publication_types": [node_text(x) for x in article.findall("./PublicationTypeList/PublicationType")],
                "source": "PubMed",
            }
        )
    return records


def crossref_record(message: dict) -> dict:
    date_parts = []
    for key in ("published-print", "published-online", "issued"):
        date_parts = message.get(key, {}).get("date-parts", [])
        if date_parts:
            break
    authors = [
        " ".join(filter(None, [x.get("given", ""), x.get("family", "")]))
        for x in message.get("author", [])
    ]
    return {
        "pmid": "",
        "pmcid": "",
        "doi": message.get("DOI", "").lower(),
        "title": (message.get("title") or [""])[0],
        "journal": (message.get("short-container-title") or message.get("container-title") or [""])[0],
        "year": date_parts[0][0] if date_parts and date_parts[0] else None,
        "authors": [x for x in authors if x],
        "publication_types": [message.get("type", "")],
        "source": "Crossref",
    }


def crossref_by_doi(doi: str) -> dict | None:
    try:
        url = "https://api.crossref.org/works/" + urllib.parse.quote(doi, safe="")
        return crossref_record(get_json(url)["message"])
    except Exception:
        return None


def crossref_by_title(title: str) -> dict | None:
    try:
        query = urllib.parse.urlencode({"query.title": title, "rows": 5})
        items = get_json("https://api.crossref.org/works?" + query)["message"]["items"]
    except Exception:
        return None
    target = normalize_title(title)
    ranked = sorted(items, key=lambda x: title_overlap(target, normalize_title((x.get("title") or [""])[0])), reverse=True)
    return crossref_record(ranked[0]) if ranked and title_overlap(target, normalize_title((ranked[0].get("title") or [""])[0])) >= 0.65 else None


class CitationMeta(HTMLParser):
    def __init__(self):
        super().__init__()
        self.values: dict[str, list[str]] = {}

    def handle_starttag(self, tag: str, attrs):
        if tag != "meta":
            return
        values = dict(attrs)
        key, value = values.get("name", "").lower(), values.get("content", "")
        if key.startswith("citation_") and value:
            self.values.setdefault(key, []).append(value)


def metadata_from_url(url: str) -> dict:
    response, size = checked_source(url, 25 * 1024 * 1024, webpage=True)
    with response:
        raw = response.read(size)
    if len(raw) != size:
        raise SafetyError("Incomplete HTML page.")
    parser = CitationMeta()
    parser.feed(raw.decode("utf-8", "replace"))
    values = parser.values
    year_match = re.search(r"(?:19|20)\d{2}", (values.get("citation_publication_date") or [""])[0])
    return {
        "pmid": (values.get("citation_pmid") or [""])[0],
        "pmcid": "",
        "doi": (values.get("citation_doi") or [""])[0].lower(),
        "title": (values.get("citation_title") or [""])[0],
        "journal": (values.get("citation_journal_abbrev") or values.get("citation_journal_title") or [""])[0],
        "year": int(year_match.group()) if year_match else None,
        "authors": values.get("citation_author", []),
        "publication_types": [],
        "source": "publisher meta tags",
        "citation_pdf_urls": values.get("citation_pdf_url", []),
    }


def normalize_title(value: str) -> str:
    return re.sub(r"[^a-z0-9]+", " ", html.unescape(value).lower()).strip()


def title_overlap(left: str, right: str) -> float:
    a, b = set(left.split()), set(right.split())
    return len(a & b) / max(1, len(a | b))


def extract_doi(value: str) -> str:
    match = DOI_RE.search(urllib.parse.unquote(value))
    return match.group().rstrip(".,;)]}").lower() if match else ""


def pubmed_author_term(name: str) -> str:
    parts = re.sub(r"\s+", " ", name.replace(",", " ")).strip().split()
    variants = [" ".join(parts)]
    if len(parts) > 1:
        variants.append(" ".join([parts[-1], *parts[:-1]]))
    variants = list(dict.fromkeys(variants))
    return "(" + " OR ".join(f'"{value}"[FAU]' for value in variants) + ")"


def enrich(record: dict) -> dict:
    links = []
    pmid, pmcid, doi = record.get("pmid", ""), record.get("pmcid", ""), record.get("doi", "")
    if pmid:
        links.append({"kind": "pubmed", "url": f"https://pubmed.ncbi.nlm.nih.gov/{pmid}/"})
    if pmcid:
        links.extend(
            [
                {"kind": "pmc", "url": f"https://pmc.ncbi.nlm.nih.gov/articles/{pmcid}/"},
                {"kind": "pmc_oa_package", "url": f"https://www.ncbi.nlm.nih.gov/pmc/utils/oa/oa.fcgi?id={pmcid}"},
                {"kind": "europe_pmc_xml", "url": f"https://www.ebi.ac.uk/europepmc/webservices/rest/{pmcid}/fullTextXML"},
                {"kind": "europe_pmc_supplements", "url": f"https://www.ebi.ac.uk/europepmc/webservices/rest/{pmcid}/supplementaryFiles?includeInlineImage=true"},
            ]
        )
    if doi:
        links.append({"kind": "doi", "url": f"https://doi.org/{doi}"})
        crossref = crossref_by_doi(doi)
        if crossref:
            try:
                message = get_json("https://api.crossref.org/works/" + urllib.parse.quote(doi, safe=""))["message"]
                links.extend({"kind": "crossref_file", "url": x["URL"]} for x in message.get("link", []) if x.get("URL"))
            except Exception:
                pass
        try:
            key = urllib.parse.quote(f"https://doi.org/{doi}", safe="")
            work = get_json(f"https://api.openalex.org/works/{key}")
            for location in [work.get("best_oa_location"), work.get("primary_location"), *work.get("locations", [])]:
                if location and location.get("pdf_url"):
                    links.append({"kind": "openalex_pdf", "url": location["pdf_url"]})
        except Exception:
            pass
    for url in record.pop("citation_pdf_urls", []):
        links.append({"kind": "publisher_pdf", "url": url})
    seen = set()
    record["links"] = [x for x in links if public_link(x["url"]) and not (x["url"] in seen or seen.add(x["url"]))]
    return record


def resolve(query: str, *, author: bool, year_from: int | None, year_to: int | None, limit: int) -> dict:
    query = query.strip()
    check_public(query)
    pmid_match = PMID_RE.search(query)
    if query.isdigit() and 6 <= len(query) <= 9:
        pmid_match = re.match(r"(\d+)", query)
    doi = extract_doi(query)
    records: list[dict] = []
    mode = "author" if author else "auto"
    if pmid_match:
        records = parse_pubmed(efetch([pmid_match.group(1)]))
        mode = "pmid"
    elif doi:
        ids = esearch(f'"{doi}"[AID]', limit)
        records = parse_pubmed(efetch(ids)) if ids else []
        if not records:
            crossref = crossref_by_doi(doi)
            records = [crossref] if crossref else []
        mode = "doi"
    elif author:
        term = pubmed_author_term(query)
        if year_from or year_to:
            term += f" AND {year_from or 1800}:{year_to or date.today().year}[PDAT]"
        ids = esearch(term, limit)
        records = parse_pubmed(efetch(ids)) if ids else []
    elif re.match(r"https?://", query, re.I):
        candidate = metadata_from_url(query)
        if re.fullmatch(r"\d{1,9}", candidate.get("pmid", "")):
            records = parse_pubmed(efetch([candidate["pmid"]]))
        elif DOI_RE.fullmatch(candidate.get("doi", "")):
            return resolve(candidate["doi"], author=False, year_from=None, year_to=None, limit=limit)
        elif candidate.get("title"):
            records = [candidate]
        mode = "url"
    else:
        ids = esearch(f'"{query}"[Title]', limit)
        records = parse_pubmed(efetch(ids)) if ids else []
        if not records:
            candidate = crossref_by_title(query)
            records = [candidate] if candidate else []
        mode = "title"
    records = [enrich(x) for x in records]
    return {"query": query, "mode": mode, "resolved_at": date.today().isoformat(), "count": len(records), "records": records}


def safe_name(value: str, limit: int = 100) -> str:
    value = html.unescape(value)
    value = re.sub(r"[<>:\"/\\|?*\x00-\x1f]", "-", value)
    value = re.sub(r"\s+", " ", value).strip(" ._-")
    return (value[:limit].rstrip(" ._-") or "未命名")


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def file_header(path: Path, size: int = 8) -> bytes:
    with path.open("rb") as handle:
        return handle.read(size)


def validate_file(path: Path) -> dict:
    result = {"path": str(path), "bytes": path.stat().st_size, "valid": True, "detail": "ok"}
    if result["bytes"] == 0:
        return {**result, "valid": False, "detail": "empty file"}
    suffix = path.suffix.lower()
    try:
        if suffix == ".pdf":
            if file_header(path, 5) != b"%PDF-":
                raise ValueError("missing PDF signature")
            try:
                from pypdf import PdfReader

                reader = PdfReader(str(path), strict=True)
                result.update({"pages": len(reader.pages), "encrypted": reader.is_encrypted})
                if reader.is_encrypted:
                    raise ValueError("encrypted PDF")
                if not result["pages"]:
                    raise ValueError("empty PDF")
            except ImportError:
                with path.open("rb") as stream:
                    stream.seek(max(0, result["bytes"] - 1024))
                    if b"%%EOF" not in stream.read():
                        raise ValueError("missing PDF end marker")
                result["detail"] = "signature and EOF only; pypdf unavailable"
        elif suffix in ZIP_OFFICE:
            with zipfile.ZipFile(path) as archive:
                bad = archive.testzip()
                if bad:
                    raise ValueError(f"corrupt member: {bad}")
                names = set(archive.namelist())
                required = {".xlsx": "xl/workbook.xml", ".docx": "word/document.xml", ".pptx": "ppt/presentation.xml"}
                if suffix in required and required[suffix] not in names:
                    raise ValueError(f"missing {required[suffix]}")
                result["members"] = len(names)
        elif any(path.name.lower().endswith(x) for x in COMPOUND):
            with tarfile.open(path) as archive:
                result["members"] = len(archive.getmembers())
        elif suffix in {".xls", ".doc", ".ppt"}:
            if file_header(path) != b"\xd0\xcf\x11\xe0\xa1\xb1\x1a\xe1":
                raise ValueError("missing OLE signature")
    except Exception as exc:
        result.update({"valid": False, "detail": str(exc)})
    return result


def safe_extract_zip(archive_path: Path, destination: Path) -> None:
    root = destination.resolve()
    with zipfile.ZipFile(archive_path) as archive:
        for name in archive.namelist():
            target = (destination / name).resolve()
            if target != root and root not in target.parents:
                raise ValueError(f"unsafe archive path: {name}")
        destination.mkdir(exist_ok=False)
        archive.extractall(destination)


def choose_destination(folder: Path, source: Path, category: str, dest_name: str | None) -> Path:
    if dest_name:
        filename = safe_name(dest_name)
    else:
        filename = source.name if source.name.startswith(CATEGORIES[category]) else CATEGORIES[category] + safe_name(source.name)
    parent = folder / category_directory(category)
    parent.mkdir(parents=True, exist_ok=True)
    return parent / filename


def category_directory(category: str) -> str:
    return {"figure": "附图", "code": "代码", "data": "数据"}.get(category, "")


def append_log(folder: Path, event: dict) -> None:
    event = {"date": date.today().isoformat(), **event}
    with (folder / "下载日志.jsonl").open("a", encoding="utf-8") as handle:
        handle.write(json.dumps(redact(event), ensure_ascii=False) + "\n")


def same_content(left: Path, right: Path) -> bool:
    if left.stat().st_size != right.stat().st_size:
        return False
    with left.open("rb") as a, right.open("rb") as b:
        while chunk := a.read(1024 * 1024):
            if chunk != b.read(len(chunk)):
                return False
        return not b.read(1)


def ingest(source: Path, folder: Path, category: str, *, move: bool, extract: bool, dest_name: str | None, source_url: str = "") -> dict:
    if source_url:
        check_public(source_url, url=True)
    source, folder = source.resolve(), folder.resolve()
    validation = validate_file(source)
    if not validation["valid"]:
        raise ValueError(f"invalid source file: {validation['detail']}")
    destination = choose_destination(folder, source, category, dest_name)
    original, counter = destination, 1
    while destination.exists():
        if same_content(source, destination):
            if move and source != destination:
                source.unlink()
            return {"status": "duplicate", "path": str(destination), "validation": validation}
        counter += 1
        destination = original.with_name(f"{original.stem}_{counter}{original.suffix}")
    target = None
    if extract and destination.suffix.lower() == ".zip":
        target = destination.with_name(destination.stem + "_解压")
        if target.exists() or target.is_symlink():
            raise FileExistsError("Extraction directory already exists. Choose a new name.")
    destination.parent.mkdir(parents=True, exist_ok=True)
    if move:
        shutil.move(str(source), destination)
    else:
        shutil.copy2(source, destination)
    if destination.stat().st_size != validation["bytes"]:
        raise IOError("size mismatch after transfer")
    extracted = ""
    if target is not None:
        safe_extract_zip(destination, target)
        extracted = str(target)
    result = {
        "status": "ingested",
        "path": str(destination),
        "category": category,
        "source_url": source_url,
        "extracted": extracted,
        "validation": validate_file(destination),
    }
    append_log(folder, result)
    return result


def download_to(url: str, destination: Path, max_bytes: int, *, verified_non_omics: bool = False) -> str:
    if WINDOWS and not verified_non_omics:
        raise SafetyError("Windows transfers require prior verification of a single non-raw file.")
    check_filename(destination.name)
    response, remaining = checked_source(url, max_bytes)
    with response, destination.open("xb") as output:
        while remaining:
            chunk = response.read(min(1024 * 1024, remaining))
            if not chunk:
                raise SafetyError("Source transfer was incomplete.")
            output.write(chunk)
            remaining -= len(chunk)
        return response.geturl()


def fetch(url: str, folder: Path, category: str, *, name: str | None, extract: bool, max_bytes: int, verified_non_omics: bool = False) -> dict:
    check_public(url, url=True)
    check_filename(name or "")
    inferred = name or Path(urllib.parse.urlparse(url).path).name or "downloaded_file"
    with tempfile.TemporaryDirectory(prefix="pubpowerliter_") as temp:
        source = Path(temp) / safe_name(inferred)
        final_url = download_to(url, source, max_bytes, verified_non_omics=verified_non_omics)
        return ingest(source, folder, category, move=False, extract=extract, dest_name=name, source_url=final_url)


def load_record(metadata_path: Path, index: int) -> dict:
    payload = json.loads(metadata_path.read_text(encoding="utf-8-sig"))
    records = payload.get("records", [payload]) if isinstance(payload, dict) else payload
    if not isinstance(records, list) or not records:
        raise ValueError("Expected a metadata object or a nonempty array of records.")
    if type(index) is not int or not 0 <= index < len(records):
        raise IndexError(f"Record index must be within 0..{len(records) - 1}.")
    if not isinstance(records[index], dict):
        raise ValueError("The selected metadata record must be a JSON object.")
    return records[index]


def prepare(metadata_path: Path, root: Path, label: str | None, index: int) -> dict:
    record = redact(load_record(metadata_path, index))
    topic = label or record.get("title") or "未命名"
    year = record.get("year")
    if year in (None, "", "未知年份"):
        year = "未知年份"
    elif not re.fullmatch(r"[0-9]{4}", str(year)):
        raise ValueError("Expected a four-digit year or an unknown year.")
    journal = record.get("journal") or "UnknownJournal"
    if not isinstance(topic, str) or not isinstance(journal, str):
        raise ValueError("Title and journal must be text.")
    folder = root / f"{safe_name(journal, 35)}_{year}_{safe_name(topic, 60)}"
    if folder.resolve().parent != root.resolve():
        raise ValueError("Archive directory must stay within its root.")
    folder.mkdir(parents=True, exist_ok=True)
    metadata = folder / "文献元数据.json"
    readme = folder / "README_来源与缺口.txt"
    if metadata.is_symlink() or readme.is_symlink():
        raise ValueError("Archive metadata and notes must not be symbolic links.")
    if metadata.exists():
        if json.loads(metadata.read_text(encoding="utf-8-sig")) != record:
            raise FileExistsError("Different metadata already exists. Choose a new --label.")
    else:
        with metadata.open("x", encoding="utf-8") as handle:
            json.dump(record, handle, ensure_ascii=False, indent=2)
    if not readme.exists():
        readme.write_text(
            "\n".join(
                [
                    "Pubpowerliter 文献归档",
                    f"题目: {record.get('title', '')}",
                    f"期刊: {record.get('journal', '')}",
                    f"年份: {record.get('year', '')}",
                    f"DOI: {record.get('doi') or '无'}",
                    f"PMID: {record.get('pmid') or '无'}",
                    f"PMCID: {record.get('pmcid') or '无'}",
                    f"建档日期: {date.today().isoformat()}",
                    "",
                    "获取日志:",
                    "",
                    "缺口:",
                    "- 待检查全文、补充材料、附表、代码和数据可用性",
                    "",
                ]
            ),
            encoding="utf-8",
        )
    return {"folder": str(folder), "metadata": str(metadata)}


def audit(folder: Path, *, hashes: bool) -> dict:
    folder = folder.resolve()
    files = [x for x in folder.rglob("*") if x.is_file() and x.name != "归档审计.json"]
    payload = [x for x in files if x.name not in {"README_来源与缺口.txt", "文献元数据.json", "下载日志.jsonl"}]
    categories = {key: 0 for key in CATEGORIES}
    invalid = []
    entries = []
    for path in payload:
        rel = str(path.relative_to(folder))
        check = validate_file(path)
        if not check["valid"]:
            invalid.append({"path": rel, "reason": check["detail"]})
        else:
            for key, prefix in CATEGORIES.items():
                if key in {"fulltext", "oa-fulltext", "accepted"}:
                    if path.parent != folder or path.suffix.lower() != ".pdf":
                        continue
                standard_pdf = key in {"oa-fulltext", "accepted"} and path.stem == prefix.rstrip("_")
                if standard_pdf or path.name.startswith(prefix) or category_directory(key) in path.relative_to(folder).parts[:-1]:
                    categories[key] += 1
                    break
        item = {"path": rel, "bytes": path.stat().st_size, "valid": check["valid"]}
        if hashes:
            item["sha256"] = sha256(path)
        entries.append(item)
    report = {
        "folder": str(folder),
        "audited_at": date.today().isoformat(),
        "payload_files": len(payload),
        "bytes": sum(x.stat().st_size for x in payload),
        "categories": categories,
        "has_fulltext": sum(categories[x] for x in ("fulltext", "oa-fulltext", "accepted")) > 0,
        "invalid_files": invalid,
        "open_gaps": ([] if sum(categories[x] for x in ("fulltext", "oa-fulltext", "accepted")) else ["fulltext not acquired"]),
        "files": entries,
    }
    (folder / "归档审计.json").write_text(json.dumps(report, ensure_ascii=False, indent=2), encoding="utf-8")
    return report


def redact(value):
    if isinstance(value, dict):
        return {key: "[redacted]" if SECRET.search(key + "=") else redact(item) for key, item in value.items()}
    if isinstance(value, list):
        return [redact(item) for item in value]
    if isinstance(value, str) and SECRET.search(decoded(value)):
        return "[redacted]"
    return value


def write_json(payload: dict, path: Path | None) -> None:
    text = json.dumps(redact(payload), ensure_ascii=False, indent=2)
    if path:
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(text, encoding="utf-8")
    print(text)


def self_test() -> None:
    from unittest import TestCase

    checks = TestCase()
    assert extract_doi("https://doi.org/10.1126/science.adz2742") == "10.1126/science.adz2742"
    assert safe_name('A:B/C*D?') == "A-B-C-D"
    author_term = pubmed_author_term("Linghua Wang")
    assert '"Linghua Wang"[FAU]' in author_term and '"Wang Linghua"[FAU]' in author_term
    with tempfile.TemporaryDirectory(prefix="pubpowerliter_test_") as temp:
        root = Path(temp)
        meta = root / "input.json"
        record = {"journal": "Demo", "year": 2026, "title": "Example"}
        for payload in (record, [record], {"records": [record]}):
            meta.write_text(json.dumps(payload), encoding="utf-8")
            prepared = prepare(meta, root, None, 0)
            assert Path(prepared["folder"]) == root / "Demo_2026_Example"
        checks.assertRaises(IndexError, load_record, meta, -1)
        checks.assertRaises(IndexError, load_record, meta, 1)
        for payload in ({"records": {}}, [None], {"year": "../outside"}):
            meta.write_text(json.dumps(payload), encoding="utf-8")
            checks.assertRaises(ValueError, prepare, meta, root, None, 0)
        meta.write_text(json.dumps({**record, "title": "Other"}), encoding="utf-8")
        checks.assertRaises(FileExistsError, prepare, meta, root, "Example", 0)
        assert load_record(Path(prepared["metadata"]), 0) == record

        source = root / "code.zip"
        with zipfile.ZipFile(source, "w") as archive:
            archive.writestr("repo/main.py", "print('ok')\n")
        folder = root / "paper"
        folder.mkdir()
        result = ingest(source, folder, "code", move=False, extract=True, dest_name=None)
        assert result["validation"]["valid"]
        extracted = Path(result["extracted"])
        checks.assertRaises(FileExistsError, safe_extract_zip, source, extracted)
        (folder / "正式全文_说明.txt").write_text("Notes", encoding="utf-8")
        (folder / "正式全文_无效.pdf").write_bytes(b"not a PDF")
        nested_pdf = extracted / "全文_作者接受稿.pdf"
        try:
            from pypdf import PdfWriter
        except ImportError:
            # Exercise the same header and EOF fallback as validate_file.
            nested_pdf.write_bytes(b"%PDF-1.4\n%%EOF\n")
        else:
            writer = PdfWriter()
            writer.add_blank_page(width=100, height=100)
            with nested_pdf.open("wb") as handle:
                writer.write(handle)
        report = audit(folder, hashes=False)
        assert report["categories"]["code"] >= 1
        assert not report["has_fulltext"] and report["open_gaps"]
        shutil.copyfile(nested_pdf, folder / nested_pdf.name)
        assert audit(folder, hashes=False)["categories"]["accepted"] == 1
    print("self-test OK")


class PublicParser(argparse.ArgumentParser):
    def error(self, message):
        # argparse normally includes rejected argument values in stderr.
        if not message.startswith("the following arguments are required:"):
            message = "invalid arguments, use --help for public inputs only"
        super().error(message)


def main() -> None:
    if hasattr(sys.stdout, "reconfigure"):
        sys.stdout.reconfigure(encoding="utf-8")
    parser = PublicParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)

    resolve_parser = sub.add_parser("resolve")
    resolve_parser.add_argument("query")
    resolve_parser.add_argument("--author", action="store_true")
    resolve_parser.add_argument("--year-from", type=int)
    resolve_parser.add_argument("--year-to", type=int)
    resolve_parser.add_argument("--limit", type=int, default=50)
    resolve_parser.add_argument("--out", type=Path)

    prepare_parser = sub.add_parser("prepare")
    prepare_parser.add_argument("--metadata", type=Path, required=True)
    prepare_parser.add_argument("--root", type=Path, required=True)
    prepare_parser.add_argument("--label")
    prepare_parser.add_argument("--index", type=int, default=0)

    ingest_parser = sub.add_parser("ingest")
    ingest_parser.add_argument("--folder", type=Path, required=True)
    ingest_parser.add_argument("--category", choices=CATEGORIES, required=True)
    ingest_parser.add_argument("--source", type=Path, nargs="+", required=True)
    ingest_parser.add_argument("--move", action="store_true")
    ingest_parser.add_argument("--extract", action="store_true")
    ingest_parser.add_argument("--dest-name")

    fetch_parser = sub.add_parser("fetch")
    fetch_parser.add_argument("url")
    fetch_parser.add_argument("--folder", type=Path, required=True)
    fetch_parser.add_argument("--category", choices=CATEGORIES, required=True)
    fetch_parser.add_argument("--name")
    fetch_parser.add_argument("--extract", action="store_true")
    fetch_parser.add_argument("--max-mb", type=int, default=200 if WINDOWS else 2048)
    fetch_parser.add_argument(
        "--verified-non-omics", action="store_true", required=WINDOWS,
        help="Confirm before transfer that this single file contains no raw omics inputs (required on Windows).",
    )
    for online in (resolve_parser, fetch_parser):
        online.add_argument(
            "--browser-checked", required=True, choices=("chrome", "edge"),
            help="Assistant attestation after checking the current browser. This script does not probe the connection.",
        )

    audit_parser = sub.add_parser("audit")
    audit_parser.add_argument("--folder", type=Path, required=True)
    audit_parser.add_argument("--hashes", action="store_true")
    sub.add_parser("self-test")

    args = parser.parse_args()
    if args.command in {"resolve", "fetch"}:
        try:
            if args.command == "resolve":
                result = resolve(args.query, author=args.author, year_from=args.year_from, year_to=args.year_to, limit=args.limit)
                write_json(result, args.out)
            else:
                result = fetch(args.url, args.folder, args.category, name=args.name, extract=args.extract,
                               max_bytes=args.max_mb * (1_000_000 if WINDOWS else 1024 * 1024),
                               verified_non_omics=args.verified_non_omics)
                write_json(result, None)
        except SafetyError as exc:
            parser.exit(2, f"error: {exc}\n")
        except Exception:
            parser.exit(1, "error: public request or archive operation failed, check the input and destination.\n")
    elif args.command == "prepare":
        try:
            write_json(prepare(args.metadata, args.root, args.label, args.index), None)
        except (ValueError, IndexError, FileExistsError) as exc:
            parser.exit(2, f"error: {exc}\n")
    elif args.command == "ingest":
        results = [
            ingest(path, args.folder, args.category, move=args.move, extract=args.extract, dest_name=args.dest_name)
            for path in args.source
        ]
        write_json({"results": results}, None)
    elif args.command == "audit":
        write_json(audit(args.folder, hashes=args.hashes), None)
    else:
        self_test()


if __name__ == "__main__":
    main()
