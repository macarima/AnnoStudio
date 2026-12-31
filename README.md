**English** · [한국어](README.ko.md)

# AnnoStudio 0.7.0 · Preview 3

> [!IMPORTANT]
> **Under active development. Only previews are available.** There is no stable release yet. Features and file formats may change.

[macOS · Apple Silicon](https://github.com/macarima/AnnoStudio/releases/download/v0.7.0-preview.3/AnnoStudio-0.7.0-preview3-macOS-arm64.zip) · [Windows · x64](https://github.com/macarima/AnnoStudio/releases/download/v0.7.0-preview.3/AnnoStudio-0.7.0-preview3-windows-x64.zip) · [Release notes and checksums](https://github.com/macarima/AnnoStudio/releases/tag/v0.7.0-preview.3)

AnnoStudio is a desktop app for reviewing protein function predictions and writing accepted annotations to a new GFF3 file.

The default workflow, **[Top Hit + GO Evidence Review](#evidence)**, keeps the product name and Gene Ontology (GO) terms from the highest-ranked reference protein. It shows which terms other proteins and Pfam domains support so you can prioritize what to review.

[Workflow](#workflow) · [Install](#install) · [Try the example](#demo) · [Databases](#databases) · [GO analysis](#go) · [Figures and tables](#figures) · [Development](#build) · [Citation](#cite) · [License](#license)

<a id="workflow"></a>
## Annotation workflow

![Protein FASTA and optional GFF3 lead to a local search or imported alignments, GO evidence review, optional InterProScan merge, manual review, GO analysis and export](docs/images/workflow-en.png)

**Figure 1.** The default workflow. Dashed purple arrows indicate optional inputs. Open an existing annotation table with the original FASTA to skip the search. You can also merge GO terms from external InterProScan XML.

[High-resolution PNG](docs/images/workflow-en.png) · [Editable SVG](docs/images/workflow-en.svg) · [Print PDF](docs/images/workflow-en.pdf)

<a id="evidence"></a>
## Top Hit + GO Evidence Review

In Preview 3, select the default option labeled `D · Top 1 with GO evidence` in **GO settings**. Earlier evaluation reports use the shorthand **D** for this workflow.

1. **Select the candidate.** Take the product name and GO terms from the top hit. If there is no primary hit, the supporting search cannot supply a replacement.
2. **Assess each term.** Count direct matches and support through descendant terms separately across other eligible taxa (TaxIDs) in the same GO aspect. The review also considers Pfam domains detected by PyHMMER, Pfam2GO mappings, alignment coverage and annotation sources.
3. **Flag terms for review.** The assessment leaves the GO list unchanged. A separate, optional InterProScan merge can change it.

Suppose a protein has two terms in the same GO aspect. Four other taxa are eligible for comparison, and the alignment and evidence codes pass the review checks.

| Term from the top hit | Evidence | Review label |
|---|---|---|
| First term | Two of four taxa match directly and the top hit has experimental evidence for this term | **Corroborated** |
| Second term | None of the four taxa support the term or any descendant | **Review** |

Both terms remain in the prediction. **Review** identifies a term to inspect first. If there are no eligible taxa and no additional support, the label is **No comparator**. These labels and scores do not estimate the probability of a correct prediction.

[Methods and sources](validation/FIXED_TOP.md) · [Evaluation across 12 species](validation/results/refined/report.md) (both in Korean)

<a id="install"></a>
## Install the preview

Download the ZIP for your platform above and extract it in full. Python is included. You can download reference databases separately in the app.

| Platform | What to open | Tested on |
|---|---|---|
| macOS · Apple Silicon | `AnnoStudio.app` | Apple Silicon Mac. Ad hoc signature, no Apple notarization. |
| Windows x64 | `AnnoStudio/AnnoStudio.exe` with `_internal` beside it | Windows 11 x64 PC. Unsigned. No WSL required. |

We tested BLAST+ and DIAMOND with full reference databases and a small query set on both systems. Windows tests covered paths with spaces and Korean characters. Tests simulated unavailable short names at the Windows API boundary. Intel Macs remain untested.

### Build from source

We used Python 3.13 on macOS and Python 3.12 on Windows for these builds.

On macOS, run these commands in Terminal.

```sh
git clone --branch v0.7.0-preview.3 https://github.com/macarima/AnnoStudio.git
cd AnnoStudio
python3.13 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
.venv/bin/python tools/build.py --distpath dist/0.7.0
```

On Windows x64, run these commands in PowerShell.

```powershell
git clone --branch v0.7.0-preview.3 https://github.com/macarima/AnnoStudio.git
Set-Location AnnoStudio
py -3.12 -m venv .venv
.\.venv\Scripts\python.exe -m pip install -r requirements.txt
.\.venv\Scripts\python.exe tools/windows_preview.py
```

The build downloads DIAMOND 2.2.9 from its official release and verifies its SHA-256 if the engine is missing. NCBI BLAST+ is optional. The macOS build uses an ad hoc signature and has no Apple notarization.

<a id="demo"></a>
## Try the example

If you built from source, open `dist/0.7.0/AnnoStudio.app` on macOS or `dist/0.7.0/windows/AnnoStudio/AnnoStudio.exe` on Windows. Switch between **EN** and **한국어** in the upper left. Switching during a run preserves inputs, filters, row selection, edits and decisions. The app remembers the last language.

1. Select **Load example → Run analysis**. The synthetic sequences and illustrative GO terms let you try the workflow offline without an account or a reference download.
2. Proteins `PROT_A` and `PROT_B` have hits and map to transcripts. `PROT_C` has no hit. `PROT_D` has a hit but no matching GFF3 feature.
3. Filter by **Linked** and click **Keep visible** to accept A and B. Double-clicking a product to edit it clears the previous acceptance, so review and accept it again.
4. **Preview GFF3 changes** shows column 9 for up to 50 target rows. Choose **Export** and select a parent directory. AnnoStudio creates a new results folder.

![Reviewing four synthetic proteins in AnnoStudio with two annotations selected for GFF3 export](docs/images/review-en.png)

### Reuse a database on Windows

To reuse a database set from a Mac, copy the entire `AnnoStudio-library` directory. In **Databases → Choose folder**, select its parent, then **Verify files → Apply**. The PC builds its own search indexes.

If the cache path contains spaces and Windows short names are unavailable, AnnoStudio stages the BLAST+ index in a separate temporary directory. If the app cannot find a suitable location, set `TEMP` to a writable path without spaces.

<a id="databases"></a>
## Install and update databases

Startup, analysis, verification and switching sets work offline. The database manager contacts official servers only when you choose **Check versions** or **Install / update**. Query sequences, GFF3 files and analysis results stay on your computer.

1. Open **Databases**. If a prepared set appears in `local-db` beside the portable app or in the source tree, click **Apply**. Otherwise use **Choose folder** to select the parent of `AnnoStudio-library`. Changing the location leaves existing files in place.
2. Select the resources and check versions, sizes and available space. Choose **Install / update**. Installation checks versions automatically and reuses release metadata for up to ten minutes in the same window. After cancellation, installing again in the same folder resumes partial files when the server supports it.
3. Click **Apply**. A full set selects **Top Hit + GO Evidence Review**. A partial set selects Top hit. Sequence searches require a protein reference or Pfam. You can use a standalone GO Basic installation when opening existing results. Search indexes are built on first use.
4. **Remember applied set at startup** restores your choice. **Clear default** disables automatic selection. Existing results and saved projects stay unchanged.
5. Updates carry over unselected files by default. Switch back through **Installed set**. If **Verify files** reports damage, reinstall the matching release or restore your backup if it is no longer available. Older sets remain on disk.

| Source | Files | Release tested in Preview 3 |
|---|---|---|
| [UniProtKB/Swiss-Prot](https://www.uniprot.org/release-notes/downloads) | `uniprot_sprot.fasta.gz` and `uniprot_sprot.dat.gz` together | 2026_04 |
| [Pfam](https://pfam-docs.readthedocs.io/en/latest/ftp-site.html) | `Pfam-A.hmm.gz` | 39.0 |
| [Gene Ontology](https://geneontology.org/docs/download-ontology/) | `go-basic.obo` | 2026-07-26 |
| [Pfam2GO](https://geneontology.org/docs/download-mappings/) | `pfam2go` | 2026-07-06 |

The tested files total **1.38 GiB**. Allow additional space for indexes, temporary files and other releases. The installer copies verified matching files from standard filenames or existing input paths, preserving the originals. To register paths without copying, choose **Custom files**.

Swiss-Prot and Pfam downloads are checked against published MD5 values and sizes. GO files are checked by ETag, size, release and format. This preview also checks known SHA-256 values for the two tested GO resources. For new GO releases, the initial download establishes a local SHA-256. Subsequent checks and analyses compare each managed file to its saved digest. The analysis records versions, sources and checksums in `analysis.json`. Disable GO Slim comparison mode if your GO release date differs from the bundled Generic GO Slim.

<a id="figures"></a>
## Figures and tables

- Open **Figures and tables** after analysis, **Open results** or **Open project**. Choose a summary, sequence identity or E-value distribution. The default workflow and method C also support a review-flag chart. InterProScan import enables a comparison of previous GO coverage with the raw XML. GO Slim and enrichment appear after running each tool.
- **Save figure** exports SVG, PDF, PNG or TIFF. Adjust the title, language, font, palette, width, transparency and resolution. PNG and TIFF support 300, 600 and 1,200 dpi. For images larger than 80 million pixels, reduce width, item count or resolution. Charts show up to two lines per GO label. Tables preserve the complete text.
- **Save table** exports XLSX, CSV or TSV. The XLSX Results sheet contains all qualifying rows and Figure contains the plotted subset. **All annotations (table)** exports one row per protein. If a GO Slim or enrichment member list exceeds 32,767 characters, the workbook stores all members on separate sheets with one GO–ID pair per row. The members column points to those sheets. Use TSV for other oversized cells or IDs containing commas.
- Summary categories can overlap. The denominator includes every protein. Identity and E-value charts use representative hits with recorded values. Review filters and acceptance decisions do not change these counts. Filtering GO branches changes the display without recalculating FDR. Enrichment dots encode study count k by size and fold enrichment by horizontal position. FDR appears on the right.

## Search and external files

- **Search** defaults to DIAMOND. For NCBI BLAST+, choose the installed `bin` directory if automatic detection fails. A reference FASTA triggers `makeblastdb` and index reuse. Existing `.pin` and `.pal` files also work. Blank `word_size`, `threshold`, `window_size` and `matrix` fields use the installed program's defaults.
- **External BLASTp / DIAMOND** accepts the original FASTA and classic BLAST XML (outfmt 5) or tab-separated outfmt 6, including gzip. XML2 and DAA are unsupported. IDs use the first FASTA header token. XML import checks IDs, lengths and aligned query segments. Verify that your TSV came from the same FASTA and that the external run completed. A missing row alone cannot distinguish an unfinished search from a query with no hits.
- The standard columns are `qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore`. Optional suffixes are `qlen slen` or `qlen slen positive`. Use **GO settings → Top hit** for 12 or 14 columns. Supply DAT or TSV mappings for external TSV names and GO terms. XML can supply hit descriptions.
- External and BLAST+ searches rank by decreasing bit score, increasing E-value and input order. XML uses each hit's first HSP. Top hit and the default workflow use E-value ≤ 1e-5 for the primary hit. GO scoring and evidence review require positive substitution counts in XML or 15-column TSV, plus DAT, Pfam and GO resources. They consider up to 20 supporting hits at E-value ≤ 1e-3 from the same search. The default local DIAMOND workflow runs a separate supporting search. Check search settings before comparing evidence between workflows.
- **Databases → Custom files** stores paths by name and release. Removing an entry preserves the original files.
- **Export FASTA** removes terminal stop markers and checks for duplicate IDs, internal stops and empty sequences. Choose zero for one file or a positive sequence count per file. `ids.tsv` records ID, filename, length and MD5. Import one InterProScan XML covering the full input. Sequential merging of multiple XML files is unsupported.

## Save and reopen projects

**Save project** writes a `.annostudio` file with the FASTA, optional GFF3 and custom GO OBO, annotations, evidence, edits, decisions, filters, pre-merge state and GO results. Review paths and embedded sequences before sharing. Large databases and external search originals are excluded. Check the search engine and references before rerunning a restored project. **Export** writes analysis files separately. Resuming interrupted calculations and full edit history are not supported.

<a id="go"></a>
## GO analysis

The app includes the 2026-07-26 Gene Ontology and Generic GO Slim. See [sources and licenses](licenses/SOURCES.txt).

1. Start an analysis or use **Open results** with the original protein FASTA and a compatible `annotations.tsv` or full-project `.annot`. GFF3 is optional. Imported result tables omit acceptance decisions and confidence scores. FASTA alone is enough to begin an XML merge.
2. Open an external InterProScan 5 protein XML or XML.gz file with GO terms. The default keeps existing GO terms and adds InterPro evidence. Check IDs, sequences, additions, removals and missing IDs before applying. Terminal FASTA stars are ignored for comparison. Proteins absent from the XML retain their annotations. Re-accept changed candidates. Merging clears previous Slim and enrichment results. Evidence labels apply only to the original terms, before merging.
3. **GO Slim** summarizes all candidates using Generic or a custom set while preserving the original terms. For the example, first merge `examples/synthetic.interpro.xml`.
4. **GO enrichment** accepts one study ID per line or a file such as `examples/study.txt`. An empty background uses the entire FASTA, including unannotated proteins. For experiments, supply the [eligible detection or selection universe](https://geneontology.org/docs/go-enrichment-analysis/). Every study ID must be in the background. For gene-level testing, supply a headerless two-column protein-to-gene TSV for every protein and use gene IDs in both lists.
5. Reopen tables in **Results**. Depending on the tools run, exports include `interpro.tsv`, `interpro_evidence.tsv`, `slim.tsv`, `slim_mapping.tsv`, `enrichment.tsv`, `enrichment_sets.tsv` and `go_settings.json`. Tables include candidates regardless of acceptance. Only accepted and mapped candidates enter GFF3.

### Statistics and comparison modes

The one-sided Fisher overrepresentation test uses k/n in the study and K/N in the full background, which includes the study. By default, terms with K ≥ 1 across GO branches enter testing, including terms with k = 0. Benjamini–Hochberg correction spans all tests. The display threshold is FDR ≤ 0.05. Enrichment tests the current full GO set independently of Slim.

Default propagation follows `is_a` and `part_of`. The [GO relations guide](https://geneontology.org/docs/ontology-relations/) explains why regulation alone does not imply participation in the regulated process. For comparisons with OmicsBox 4.2.6, select the comparison options separately for merging, Generic Slim and enrichment. These modes follow three additional regulatory relations. Comparison merges may remove some existing terms. Direct import of OmicsBox project files is unsupported.

## Analyze your own data

- Provide a protein FASTA, optionally gzipped. IDs are the first tokens in the headers and must be unique.
- For a local search, drag a protein FASTA, DIAMOND `.dmnd` or Pfam-A HMM into the corresponding field, or browse for it. Protein references and Pfam can be combined.
- Use a matching Swiss-Prot `.dat` or `.dat.gz` for product names and GO terms. A custom TSV needs `id` and `product` headers, with an optional `go` column. An identifier such as `sp|P12345|…` maps to `P12345`. FASTA alone provides descriptions. A standalone `.dmnd` provides hit IDs.
- The default workflow uses the top DIAMOND 2.2.9 blastp sensitive-mode hit at E-value ≤ 1e-5. The second search supplies evidence. QCov measures the aligned query span as a percentage of query length. The app does not validate GO NOT qualifiers or infer orthology.
- PyHMMER uses Pfam-A gathering thresholds and records Pfam accessions. It does not generate domain coordinates or convert Pfam accessions to InterPro IDs.
- Optional GFF3 mapping compares mRNA/transcript and CDS identifiers, including `protein_id` and `transcript_id`, and follows `Parent`. A CDS with an ID can be used when transcripts are absent. Ambiguous mappings are excluded from writes. Transcript-specific predictions remain at transcript level.

## Compare GO evidence

1. Supply the protein FASTA, reference proteins, matching Swiss-Prot DAT and Pfam-A. The synthetic example uses Top hit.
2. **Top Hit + GO Evidence Review** is the default. Choose A, B, C or Top hit in **GO settings**. Use Top hit for incomplete references or a custom TSV mapping. The app detects `go-basic.obo` and `pfam2go` beside the DAT. Other paths can be selected manually.
3. For C, an optional NCBI TaxID enables lineage scoring using the local DAT. Use one species per run. Leave it blank for mixed samples or an absent TaxID.
4. Select a protein and **Compare GO evidence**. A and B calculate both scores. C reselects the representative hit. The default workflow keeps the original top hit. Both show support from other hits and Pfam, with a **GO review flags** filter.
5. In the default workflow, **Methods and sources** distinguishes DiamondScore, scores excluding the top hit, PANNZER2 alignment criteria and AnnoStudio's own categories. Missing comparator data means relative assessment is deferred.
6. `go_scores.tsv` records evidence per GO term. C writes `hit_ranking.tsv` and the default workflow writes `support_hits.tsv`. Accepting a transcript exports flagged terms too. See the Korean method notes for [A/B](validation/POLICIES.md), [C](validation/REPRESENTATIVE.md) and [Top Hit + GO Evidence Review](validation/FIXED_TOP.md).

## Exports and repeat runs

- `annotated.gff3` is created only with GFF3 input. The app preserves coordinates, IDs and existing attributes. When a different product already exists, the new candidate goes into `annostudio_product`. GO, Pfam and InterPro values are deduplicated in `Ontology_term` and `Dbxref`. Existing custom attributes are preserved.
- `annotations.tsv` contains every candidate. `analysis.json` records paths, hashes, options and versions. Review local paths before sharing.
- Load the plain GFF3 as a track in JBrowse 2 with the same reference genome. BGZF, Tabix, FASTA indexes and `config.json` export are planned. This preview has no embedded browser or local web server.
- The app cache stores indexes and completed DIAMOND results under `search` for matching future runs. There is no mid-run resume or automatic cache eviction.
- App RAM measures the GUI process only. DIAMOND runs separately. Cancellation can take longer during preparation of large files and HMM searches.

<a id="build"></a>
## Development

The published Windows ZIP is a native Windows build. To build the separate experimental portable ZIP on a Mac, install the requirements and LLVM tools `clang`, `lld-link`, `llvm-dlltool`, `llvm-rc` and `llvm-cvtres`. Run `python tools/win64/portable.py`. The pinned URLs and checksums are in `tools/win64/packages.json`. The build writes to `dist/0.7.0/windows`. The target PC needs no build tools. Launch the portable EXE with `ANNOSTUDIO_SELF_TEST=1` in its process environment for diagnostics. The test writes `%TEMP%/AnnoStudio-self-test.log` and startup exceptions go to `%TEMP%/AnnoStudio-startup.log`.

For native builds, `tools/build.py` uses the Python environment of the target OS. On Windows, `tools/windows_preview.py` builds, tests and archives the preview with a SHA-256 checksum. An existing `engines/diamond.exe` can be used for a custom Windows build.

Run the following checks from an activated development environment on macOS after building the engine.

```sh
python -m unittest discover -v
QT_QPA_PLATFORM=offscreen python -m tests.gui
ANNOSTUDIO_SELF_TEST=1 dist/0.7.0/AnnoStudio.app/Contents/MacOS/AnnoStudio
```

<a id="cite"></a>
## How to cite AnnoStudio

Please cite the version you used. For Preview 3, use [CITATION.cff](CITATION.cff) or the following reference.

> Kim, H.-S. (2026). *AnnoStudio* (Version 0.7.0 Preview 3) [Computer software]. GitHub. https://github.com/macarima/AnnoStudio/releases/tag/v0.7.0-preview.3

<a id="license"></a>
## License

Copyright © 2026 Hui-Su Kim (macarima). AnnoStudio's own code, including version 0.7.0 Preview 3, is licensed under the [GNU General Public License, version 3 or any later version](LICENSE) (`GPL-3.0-or-later`).

Third-party software and data retain their own licenses. See [sources and notices](licenses/SOURCES.txt) for details, including the FASTA handling and DIAMOND output fields adapted from Eukgene.

**English** · [한국어](README.ko.md)
