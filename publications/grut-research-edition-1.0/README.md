# Grand Responsive Universe Theory · Research Edition 1.0

**Archival preprint package prepared for author review.** GRUT is a working framework for physical organization, historical identity and emergent causal structure. It contains mathematical constructions, computational evidence, negative results and open problems. The foundational verdict is **B/C**. The program reports **zero new fundamental physical laws** and no distinctive empirically confirmed prediction.

**Frozen manuscript.** TestingGRUT commit `759b0d604430ddd08b52ed9b1239e3a993740d59`, path `books/GRUT_WORKING_THEORY.md`. Its SHA-256 is `b495ed5996e6431444a344a95f45a7d7da636d1c8e7d9e23c99a26d3b66cf7c2`. The PDF is an export of that exact source. The GitHub working copy can continue to change. [Frozen manuscript](https://github.com/ryangrvr/TestingGRUT/blob/759b0d604430ddd08b52ed9b1239e3a993740d59/books/GRUT_WORKING_THEORY.md) · [Living manuscript](https://github.com/ryangrvr/TestingGRUT/blob/grut-working-theory/books/GRUT_WORKING_THEORY.md)

## Archive contents

| File | Purpose |
|---|---|
| GRUT_WORKING_THEORY.pdf | Publication manuscript with selectable text, links and bookmarks. |
| GRUT_WORKING_THEORY.md | Exact editable source of the released manuscript. |
| CLAIM_EVIDENCE_MAP.csv | 50 entries mapping central claims to their premises, outputs, fixed sources and reproduction status. |
| ASSUMPTION_LEDGER.csv | A01–A25 from Chapter 20, with their scope and status. |
| REPRODUCTION_PACKAGE.zip | Pinned central experimental packets, their input dependencies and recorded outputs, and this edition's builder reruns. |
| NEGATIVE_RESULTS.md | Retained failures and rejection conditions. |
| INDEPENDENT_REVIEW.md | Actual verification standing and priorities for an external replay. |
| CHANGELOG.md | The changes from the earlier living manuscript. |
| ZENODO_METADATA.json and CITATION.cff | Proposed deposit fields and citation information. |
| LICENSES/ | Source notices and rights scope. |
| build_pdf.py and SHA256SUMS | The PDF export procedure and integrity manifest. |

The archive includes the central numerical evidence. Appendix B indexes the wider research history through fixed GitHub revisions. Historical prose, device controls, and external benchmarks retain their own status. Original packets may contain contextual links from their first distribution. The included standalone replay steps use local inputs.

## Verify and reproduce

Unzip this edition, enter its root folder, and run `sha256sum -c SHA256SUMS`. Extract `REPRODUCTION_PACKAGE.zip` to a fresh directory. Verify that directory's own `SHA256SUMS`. Its README lists the exact replay locations and software versions. Use the thresholds in the original protocol for runs on a different arithmetic platform. An original raw file, a fresh builder rerun and independent review have separate standing.

To rebuild the manuscript PDF, use Pandoc with LibreOffice Writer and the Python package `python-docx==1.2.0`. Run `python3 build_pdf.py GRUT_WORKING_THEORY.md GRUT_WORKING_THEORY.pdf`. The archive records the renderer versions. PDF bytes can vary with platform, fonts and export metadata.

## Deposit fields

The proposed creator is D. Ryan Grover, following the repository's established attribution. The metadata describe a publication preprint with accompanying source and evidence, version 1.0. Confirm the creator and rights fields, select the PDF as the default preview, and define the publication date when the edition is deposited. The current manuscript pin serves as the citation until a version DOI exists. The DOI for a different GRUT record should remain attached to that record. A deposit and an independent scientific evaluation are distinct events. [Zenodo deposit instructions](https://help.zenodo.org/docs/deposit/create-new-upload/) · [Zenodo version guidance](https://help.zenodo.org/docs/deposit/manage-versions/)

An external reproduction can be filed against the fixed commit, with source hashes, commands, raw evidence, and differences from the reported results. The first priorities are the physical status of relational reference registers, the protection–readout inequality, and a blinded reproduction of the mediator comparisons. Geometry and law selection remain research targets.
