# A negative regular symmetric Hadamard matrix of order 676

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25217120.svg)](https://doi.org/10.5281/zenodo.25217120)

Dylan Plummer, 14 December 2026. Preprint: [`note/srg676.pdf`](note/srg676.pdf). Archived at [doi:10.5281/zenodo.25217120](https://doi.org/10.5281/zenodo.25217120).

## Results

- An **RSHCD(676, −)**: a symmetric Hadamard matrix of order 676 with diagonal +1 and row sum −26 ([`data/R.txt`](data/R.txt)). Its existence was open in [Brouwer's table](https://aeb.win.tue.nl/graphs/srg/srgtab651-700.html) ("RSHCD–?").
- It gives strongly regular graphs with parameters **(676, 324, 154, 156)** and **(676, 351, 182, 182)**, both open in the table. The second is also the incidence matrix of a symmetric 2-(676, 351, 182) design with a polarity without absolute points.
- At least 128 pairwise nonisomorphic graphs with parameters (676, 324, 154, 156) ([`graphs/sample.g6`](graphs/sample.g6)).

## Construction

The matrix modifies the block construction of Wallis and Whiteman for the conference matrix of order 26.

- **The core.** The core W on L = F₅² is split into three pieces E₁, E₂, E₃. The pieces belong to the pairs of linear forms (u, v), (u+v, u−v) and (u+2v, u−2v), whose six kernels are the six lines through 0.
- **The signed tournaments.** Each piece is tensored with its own signed tournament Cᵢ of order 13, with entries 0, 1, ±2 and CCᵀ = 27I − 2J.
- **Why the pieces do not interact.** The pieces act on mutually orthogonal subspaces, so H² = 676I needs no conditions between the tournaments.
- **The switch.** In this larger family there is a ±1 eigenvector e of H for −26. Then R = diag(e) H diag(e) has row sum −26.

## Verify

```sh
./verify_all.sh            # about 20 seconds; numpy, networkx, a C++17 compiler
FULL=1 ./verify_all.sh     # adds |Aut|, K4 counts and the 128 examples (python-igraph; about 5 minutes in all on 4 threads)
```

To load a graph:

```python
import networkx as nx
G = nx.read_graph6("graphs/srg676_324_154_156.g6")
```

## Layout

- **`graphs/`**
  - `srg676_324_154_156.g6` is the primary graph, `srg676_351_182_182.g6` its complement, and `sample.g6` holds 128 examples, primary first.
  - Vertex order: the single point, the plane, 13 planes in the first large block, then 13 planes in the second. Within a plane the index is 5u + v.
- **`data/`**
  - `R.txt`: the matrix R, one row of signs per line.
  - `C1.txt`, `C2.txt`, `C3.txt`: the tournaments, written with `.`, `1`, `+`, `-` for 0, 1, 2, −2.
  - `e.txt`: the sign vector.
  - `catalogue.txt`: 26 pairwise nonisomorphic signed tournaments satisfying (1), assembled during the search from an earlier enumeration in the campaign (not claimed complete).
  - `sample.txt`: the third tournaments of the 128 examples, C₃ and 127 chosen at random by `family.py` (Python `random.Random(676)`; the file preserves the choice in case the generator changes between Python versions).
  - `profiles.txt`: their K₄ profiles.
- **`construct/`**: the original programs, with their recorded outputs.
  - `certificate.py` checks the sign vector.
  - `construct.py` builds R and both graphs.
  - `family.py` finds the 92,016 admissible third tournaments and writes the 128 examples.
  - `audit.py` is a standard-library verifier, with |Aut| by K₄ counts and color refinement.
  - `sample_check.cpp` is an independent K₄-profile checker.
  - `discovery/` replays the search branch that found the solution: `merge.cpp` reads `../../data/catalogue.txt` and `lines` (the direction-difference pattern of the successful branch), `hit.txt` is the saved result, and `decode.py` turns it into the tournaments and certificate vectors. The existence proof does not depend on it. Replay: `cd construct/discovery && g++ -O3 -std=c++17 merge.cpp -o /tmp/merge676 && /tmp/merge676 > /tmp/replay.txt && cmp /tmp/replay.txt hit.txt && python3 -I decode.py hit.txt` (`verify_all.sh` runs this; the search order may depend on the C++ standard library).
- **`verify/`**: independent checks written from the note (`g6io.py` is a small graph6 reader).
  - `rebuild.py` rebuilds H, e, R and both graphs from the text of `note/srg676.tex` and compares them with the files bit for bit.
  - `formulas.py` checks the displayed formulas of Sections 2 and 3 numerically (random vectors from NumPy `default_rng(676)`).
  - `tournaments.py` checks the stated structure of C₁, C₂, C₃ (regular tournaments, signs, isomorphism, automorphism groups).
  - `props.py` checks |Aut| = 2, the K₄ counts and the 128 distinct profiles.
  - `verify_all.log` is the recorded output of `FULL=1 ./verify_all.sh`.
- **`note/`**: the preprint. Its figure is written by `figures/mkfig.py`. Build with `cd note && pdflatex srg676 && pdflatex srg676`.

## Credit

The construction was found by GPT 6.3 Astra (OpenAI): the split of the core along three pairs of directions, the signed tournaments, the sign vector and the family of third tournaments. The independent audit, the figures and a first draft of the note were produced with Claude Opus 5.5 (Anthropic). The author verified all results.

## License

[CC BY 4.0](LICENSE).
