# Source routing and completeness checks

Read this reference when resolving an author/title, when the publisher page has multiple assets, or when direct download fails.

## Identity resolution

Use at least two matching signals before archiving a paper: exact/near-exact title, DOI, PMID, author list, journal/year, or institutional affiliation. DOI is the primary family key. Merge an erratum/correction and a preprint with the published article, but save each distinct document.

For author requests:

- Prefer ORCID or an official faculty profile when available.
- In PubMed, combine the author field with affiliation, date range, topic, or coauthor terms for common names.
- Present candidates rather than downloading an ambiguous namesake's work.
- “All work” means all verified results in the user's requested date range, including online-ahead-of-print records; deduplicate later issue assignment.

## Retrieval ladder

| Source | What to collect | Notes |
|---|---|---|
| PubMed / Crossref / DOI | canonical metadata, related corrections | Metadata only; DOI landing page is authoritative for publisher assets. |
| PMC OA package | PDF/XML, inline figures, supplements, source files | Prefer the OA package over scraping individual PMC links. |
| Europe PMC | full-text XML and supplementary ZIP | Useful fallback when the PMC OA package is unavailable. |
| Publisher | version of record, all listed supplementary files, source data, checklists | Inspect the supplement section and the supplement PDF's own contents page. |
| OpenAlex / institutional repository | legal OA or author-accepted manuscript | Label the version accurately; do not rename an author manuscript as publisher version. |
| GitHub / GitLab | code, small paper-specific data, README, release metadata | Save archive plus extraction; do not clone full Git history unless needed. |
| Zenodo / Figshare / OSF | code/data release and metadata | Preserve DOI/version and download manifest. |
| GEO / SRA / ArrayExpress / dbGaP | accession and public metadata, raw omics files only on an authorized Linux server directly from source when requested | Do not treat controlled-access data as a missing downloadable attachment. |

## Attachment detection

Search link labels, URLs, and the supplement contents for:

- `supp`, `suppl`, `supporting`, `appendix`, `esm`, `mmc`, `moesm`;
- `table`, `source data`, `data s`, `dataset`, `checklist`, `reporting summary`;
- `code availability`, `data availability`, `resource availability`, `key resources`;
- formats PDF, DOCX, XLSX, CSV, TSV, ZIP, TAR.GZ, R, PY, IPYNB, images, and videos.

Inventory every paper-specific publisher asset. Apply the transfer checks in [SKILL.md](../SKILL.md) to each file before any browser or direct download. Check archive contents from an official file listing first. If raw omics inputs cannot be ruled out, leave the package off Windows. Preserve original publisher filenames after the Chinese category prefix. If a supplementary PDF says a table or checklist is a “separate file,” that file remains a real gap until found or the publisher confirms it is unavailable.

## Browser connection and institutional access

Before any online lookup, follow [the browser and institutional login procedure](browser-access.md). Verify the live Chrome or Edge extension first. If missing, set up one supported browser and retest. Use the connected profile when checking publisher pages, including subscriptions, even if an open copy was found. If a publisher shortcut stalls, check for a blocking dialog and use the full institution selector. Recheck the DOI, affiliation and article body after sign-in. Keep credentials in the verified login UI. A challenge, 403, 418 or unverified download size leaves access undetermined. If an authorized full text can only be read online, record that limitation separately.

## Completeness matrix

Classify each expected category as one of:

- `acquired`: file exists and passed validation;
- `not_published`: the article/publisher states no separate asset exists;
- `external_accession`: data live in an accession or controlled repository, with identifier recorded;
- `blocked`: a known file exists but requires login, CAPTCHA, subscription, or user action;
- `missing`: a known expected file has not been obtained after all safe routes;
- `unknown`: not yet checked.

Only `blocked`, `missing`, and `unknown` are open gaps. Do not call a folder complete merely because it contains one PDF.
