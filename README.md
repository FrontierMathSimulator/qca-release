# Quantum Cellular Automata and Fusion Chains

John Doe · [CC0 1.0 Universal](LICENSE) · [Reproducibility](reproducibility/README.md)

This collection studies the transport of quantum information in fusion spin chains. The papers treat the classification of local automorphisms modulo finite-depth circuits, arithmetic obstructions to transport, and the relationship between local equivalence and numerical indices.

Each paper has one canonical Quarto manuscript. The Pages workflow generates full HTML, searchable PDF and Markdown editions. The Deployments panel provides the site address.

<!-- papers:start -->
| Article | Source | Citation |
|---|---|---|
| Index spectra and forced non-self-duality on quaternion fusion boundaries | [Manuscript](papers/quaternion-boundaries/paper/manuscript.qmd) | [CFF](papers/quaternion-boundaries/CITATION.cff) |
| Locality and spectral rigidity for fusion spin chains | [Manuscript](papers/spectral-rigidity/paper/manuscript.qmd) | [CFF](papers/spectral-rigidity/CITATION.cff) |
| Recurring cuts and two-sided factorizations of fusion spin chains | [Manuscript](papers/recurring-cuts/paper/manuscript.qmd) | [CFF](papers/recurring-cuts/CITATION.cff) |
| Exact index images and chain equivalence at PSU(3) level four | [Manuscript](papers/rank-five/paper/manuscript.qmd) | [CFF](papers/rank-five/CITATION.cff) |
| Twist-dependent square-root indices on cyclic fusion chains | [Manuscript](papers/cyclic-indices/paper/manuscript.qmd) | [CFF](papers/cyclic-indices/CITATION.cff) |
| An index-one automorphism with exactly linear spread modulo circuits | [Manuscript](papers/index-one/paper/manuscript.qmd) | [CFF](papers/index-one/CITATION.cff) |
| A fusion-ring index for generalized translations modulo circuits | [Manuscript](papers/translation-units/paper/manuscript.qmd) | [CFF](papers/translation-units/CITATION.cff) |
| A marked cut invariant for fusion chains modulo finite-depth circuits | [Manuscript](papers/marked-cuts/paper/manuscript.qmd) | [CFF](papers/marked-cuts/CITATION.cff) |
| A free group invisible to the numerical index and braided action | [Manuscript](papers/free-kernel/paper/manuscript.qmd) | [CFF](papers/free-kernel/CITATION.cff) |
| A finite-window integer index for a nonintegral fusion chain | [Manuscript](papers/finite-window/paper/manuscript.qmd) | [CFF](papers/finite-window/CITATION.cff) |
| Finite tests for cut classes and the unit group of a six-grade chain | [Manuscript](papers/membership/paper/manuscript.qmd) | [CFF](papers/membership/CITATION.cff) |
| Attracting-Line Extraction and Complete Digit Systems in Rank-Two Iwahori Orders | [Manuscript](papers/rank-two-iwahori-extraction/paper/manuscript.qmd) | [CFF](papers/rank-two-iwahori-extraction/CITATION.cff) |
| A completeness criterion for the index and braided action on primitive fusion chains | [Manuscript](papers/joint-kernel/paper/manuscript.qmd) | [CFF](papers/joint-kernel/CITATION.cff) |
| The arithmetic of hidden transport on fusion chains | [Manuscript](papers/hidden-arithmetic/paper/manuscript.qmd) | [CFF](papers/hidden-arithmetic/CITATION.cff) |
| A growth classification for quantum cellular automata on primitive fusion chains | [Manuscript](papers/spread-growth/paper/manuscript.qmd) | [CFF](papers/spread-growth/CITATION.cff) |
| A dimension–range tradeoff for quantum cellular automata on fusion chains | [Manuscript](papers/resource-law/paper/manuscript.qmd) | [CFF](papers/resource-law/CITATION.cff) |
| A stable classification of quantum cellular automata on fusion chains | [Manuscript](papers/stable-classification/paper/manuscript.qmd) | [CFF](papers/stable-classification/CITATION.cff) |
| Completeness of the index and braided action at finite resolution | [Manuscript](papers/finite-resolution/paper/manuscript.qmd) | [CFF](papers/finite-resolution/CITATION.cff) |
| The range cost of a chiral fermion translation | [Manuscript](papers/chiral-range/paper/manuscript.qmd) | [CFF](papers/chiral-range/CITATION.cff) |
| Local probes do not separate quantum cellular automata of unknown range from circuits | [Manuscript](papers/hidden-flow/paper/manuscript.qmd) | [CFF](papers/hidden-flow/CITATION.cff) |
| Quantum phases are determined at the correlation scale | [Manuscript](papers/local-determination/paper/manuscript.qmd) | [CFF](papers/local-determination/CITATION.cff) |
| Local entropy conditions imply a gapped parent Hamiltonian | [Manuscript](papers/entropy-gap/paper/manuscript.qmd) | [CFF](papers/entropy-gap/CITATION.cff) |
| Local reduced states determine chiral topological phases | [Manuscript](papers/chiral-phases/paper/manuscript.qmd) | [CFF](papers/chiral-phases/CITATION.cff) |
<!-- papers:end -->

## Build the collection

Use Python 3.11 or 3.12 and Quarto 1.10.18. Install Python dependencies from the pinned lock file.

~~~powershell
py -3.11 -m venv .venv
.venv\Scripts\python -m pip install --require-hashes -r requirements.lock
.\scripts\build-paper.ps1
~~~

~~~bash
python3 -m venv .venv
.venv/bin/python -m pip install --require-hashes -r requirements.lock
bash scripts/build-paper.sh
~~~

List the paper names with `.\scripts\build-paper.ps1 --list`. To build one article use `.\scripts\build-paper.ps1 free-kernel` or `bash scripts/build-paper.sh free-kernel`. Pass `--jobs 1` to render sequentially. Set `QUARTO_BIN` or `PYTHON_BIN` to use a specific executable.

The [build script](scripts/publish.py) reads `papers/<slug>/paper/manuscript.qmd` and its bibliography. It applies the shared Gelasio fonts, MathML presentation and AMS citation style, and derives each paper's citation file, HTML metadata and cross-paper bibliography from the manuscripts. The GFM abstract is generated from the same front matter as the other two editions. There is no separate Markdown manuscript to maintain.

The output for each article is `docs/<slug>/index.html`, `paper.pdf` and `paper.md`, with a PDF copy at `papers/<slug>/paper/main.pdf`. Run `python -m http.server 8000 --directory docs` and open [the local catalogue](http://localhost:8000/). Local builds use relative links and metadata so the editions are portable. The Pages workflow takes the public base URL from GitHub Pages for rendering and validation. Missing or loopback deployment URLs stop the release. Generated editions are ignored by Git.

For a complete downloadable copy run `.\scripts\build-paper.ps1 --bundle` on Windows or `bash scripts/build-paper.sh --bundle` on Linux or macOS. The resulting `results/qca-release-editions.zip` includes the catalogue, all three editions of every paper and the self-contained `sources.zip`. To edit or rebuild, extract the source archive and follow the installation steps above.

## Reproduction and publication

Run `.\scripts\reproduce.ps1` or `bash scripts/reproduce.sh` for the deterministic calculations. See the [guide](reproducibility/README.md) and [manifest](reproducibility/MANIFEST.md) for the coverage of each command. Run `python scripts/validate-publication.py --check-citations` with the environment active after building all articles. The workflows under `.github/workflows` build and validate the three editions for every publication.

To add a paper, follow the existing paper directory layout, set a unique collection order and directory slug, and add the associated reproduction entry. Refresh the article table and citation metadata with `python scripts/publish.py --metadata`. Use the individual paper's CITATION.cff when citing it.

## License

All original manuscripts, calculations, data and documentation in this collection are dedicated to the public domain under [CC0 1.0 Universal](LICENSE). Fonts and the CSL style retain their own licenses. See [third-party notices](THIRD_PARTY_NOTICES.md).
