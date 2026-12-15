# DAW
A linear-time C++17 tool for computing **Discriminative Absent Words (DAWs)** of two string collections and alignment-free distance matrices for genome datasets.

Given two collections of words `X` and `Y` (over any alphabet of up to 254 symbols), it extracts the set `D(X,Y)` of distinct DAWs and the multiset `D_M(X,Y)` of all their occurrences in `O(N)` time and `9N` bytes of working RAM, computes length-weighted dissimilarity measures (`delta_k`, `delta tilde_k`), and scales to all-pairs comparisons of FASTA genome datasets.

The implementation is single-threaded, in-memory, and organized in layers: `daw_set.cpp` implements the core string algorithm, `daw_stats.cpp` turns the DAWs into length-based counters and distances, and `daw_fasta.cpp` extends the pipeline to FASTA datasets.

## Pre-requisites
You need `gcc` and `g++` (C++17), plus `bash` to use the helper scripts (works on Linux, macOS and Windows via Cygwin, MSYS2, Git Bash or WSL).
The suffix array is built with [libsais](https://github.com/IlyaGrebnov/libsais) (Apache-2.0), whose sources are already included in `libsais/`: no external library has to be installed.

Build everything with:
```bash
chmod +x scripts/build.sh
./scripts/build.sh
```

This creates `bin/daw` (interactive menu or command line) and `bin/daw_distance_matrix` (PHYLIP distance matrices). For a single pair of genomes with `N >= 2^31` symbols, compile with 64-bit indexes instead (`bin/daw64`, `17N` bytes of working RAM instead of `9N`):
```bash
./scripts/build.sh --64
```

To build the programs and run them on all the test cases in `data/` at once, collecting the results in `test_results/`, run `scripts/run_test.sh`:
```bash
chmod +x scripts/run_test.sh
./scripts/run_test.sh
```

### Manual compilation (without `bash`)
If `.sh` scripts cannot be executed in your environment (for example, on Windows Command Prompt or PowerShell without `bash`), compile the binaries directly from the repository root with `gcc` and `g++`, into the same `bin/` folder used by `scripts/build.sh` (append `.exe` to the output names on Windows):
```bash
mkdir bin
gcc -O3 -c libsais/libsais.c -o libsais/libsais.o
g++ -O3 -std=c++17 main.cpp libsais/libsais.o -o bin/daw
g++ -O3 -std=c++17 daw_distance_matrix.cpp -o bin/daw_distance_matrix
```

For 64-bit indexes (`N >= 2^31`), compile and link both `libsais64.o` and `libsais.o` (`libsais64` calls `libsais` internally on small recursion levels):
```bash
gcc -O3 -c libsais/libsais.c -o libsais/libsais.o
gcc -O3 -c libsais/libsais64.c -o libsais/libsais64.o
g++ -O3 -std=c++17 -DDAW64 main.cpp libsais/libsais64.o libsais/libsais.o -o bin/daw64
```

## How it works
For two collections of words `X` and `Y`, a DAW is a word that occurs in one collection and is absent from the other, and that is minimal with this property ([DLT26]). The distances rely only on the DAW lengths:

```text
delta_k(X,Y)       = sum over the lengths l >= k of  distinct_daw(X,Y,l) / l^2
delta tilde_k(X,Y) = sum over the lengths l >= k of  occurrences(X,Y,l) / l^2
```

where `distinct_daw` counts the distinct DAWs of length `l` (set `D(X,Y)`) and `occurrences` counts all their occurrences (multiset `D_M`). With `k = 1` these yield `delta` and `delta tilde`. Since the per-length counters do not depend on `k`, the DAWs are computed **once** and any threshold `k` can be evaluated afterwards.

| File | Role |
|---|---|
| `daw_set.cpp` | Linear-time (`O(N)`) algorithm of [DLT26] in `9N` bytes of working RAM: outputs every DAW of two collections. |
| `daw_stats.cpp` | Built on `daw_set.cpp`: counts DAWs by length and computes `delta_k` and `delta tilde_k`. |
| `daw_fasta.cpp` | Built on `daw_stats.cpp`: processes all genome pairs in a directory of FASTA files to produce a TSV statistic of the DAWs. |
| `daw_distance_matrix.cpp` | Reads the TSV statistics of `daw_fasta.cpp` and writes PHYLIP distance matrices with delta_k and tilde_k. |
| `main.cpp` | Unified entry point: interactive menu (no arguments) or scriptable CLI (`--files`, `--distances`, `--fasta`). |

## Usage
`bin/daw` supports three operations and can be invoked in two ways:
- **without arguments**, it opens an interactive menu that prompts for one parameter at a time (pressing Enter accepts the default shown in brackets);
- **with arguments**, the first flag selects the operation and no prompt is shown:

```bash
bin/daw --files <X.txt> <Y.txt> [--out <output_directory>]                  # DAWs of two word collections
bin/daw --distances <X.txt> <Y.txt> [--k <N>]                                  # delta and delta tilde of two word collections
bin/daw --fasta <DATASET_DIR> [--out <output_directory>] [--rc] [--resume]     # all pairs of genomes in a FASTA dataset
bin/daw --help
```

Any invalid, missing or misplaced option (such as `--rc` with `--files`) prints an error message and exits immediately.

### 1. Computing the DAW statistics of a dataset
Place one FASTA file (`.fa`, `.fna`, `.fasta`) per genome in a directory and run:
```bash
bin/daw --fasta <dataset_directory> [--out <output_directory>] [--rc] [--resume]
```
A sample command would be:
```bash
bin/daw --fasta data/mammalian --out out_mammalian
```

`--rc` includes the reverse complement of every region and `--resume` continues an interrupted run (default output directory: `daw_output`).

Running `bin/daw` without arguments asks for the same parameters interactively:
```text
=== Discriminative Absent Words ===
  1) Write daw_set.txt and daw_m_set.txt (the DAWs of two collections of words)
  2) Compute delta and delta tilde of two collections of words
  3) Run on a dataset of FASTA files (pair_length_statistics.tsv)
  0) Exit
Choose an option: 3
Dataset directory (one FASTA file per genome): data/mammalian
Output directory [daw_output]: out_mammalian
Add the reverse complement of every region (--rc)? (y/n) [n]: n
```

The standalone binary `daw_fasta` can also be compiled and run directly (see `daw_fasta.cpp` for compile commands):
```bash
./daw_fasta data/ebolaviruses out_ebola --rc
```

The output directory contains:
- `pair_length_statistics.tsv`: one row per genome pair and DAW length, reporting distinct DAWs and total occurrences;
- `completed_pairs.tsv`: one row per completed genome pair (used by `--resume`).

### 2. Computing the distance matrices
This step is fast and can be repeated for any number of thresholds `k` without recomputing the DAWs:
```bash
bin/daw_distance_matrix <statistics_directory> <k1> [k2 k3 ...] [--distance delta|tilde|both]
```
A sample command would be:
```bash
bin/daw_distance_matrix out_mammalian 1 5 10
```

For each threshold `k`, the matrices are written in the **current directory** in PHYLIP format (number of genomes on line 1, followed by one tab-separated row per genome in alphabetical order):
```text
deltaK/delta_k1.phy    tildeK/tilde_k1.phy
deltaK/delta_k5.phy    tildeK/tilde_k5.phy
deltaK/delta_k10.phy   tildeK/tilde_k10.phy
```

`--distance` selects which matrices to output: `delta` (distinct DAWs), `tilde` (all occurrences), or `both` (default). The resulting `.phy` files can be passed directly to phylogenetic tree builders (such as Neighbor-Joining or UPGMA).

### 3. DAWs and distances of two word collections
For two plain-text files containing one word per line (empty lines are ignored):
- `--files <X.txt> <Y.txt> [--out <DIR>]` (menu option `1`) writes `daw_set.txt` (set `D(X,Y)`) and `daw_m_set.txt` (multiset `D_M`) in `DIR` (default: `.`). Each row has the format `d  p  length`, where `d` is the 0-based word index (words of `X` followed by words of `Y`), `p` is the 0-based starting offset in that word, and `length` is the DAW length.
- `--distances <X.txt> <Y.txt> [--k <N>]` (menu option `2`) prints `delta` and `delta tilde` (`delta_k` and `delta tilde_k` when `--k N` is given; default `k = 1`).

### Input Formats
- **FASTA datasets (`--fasta`):** one FASTA file (`.fa`, `.fna`, `.fasta`) per genome inside `<dataset_directory>`. Multi-chromosome or multi-contig FASTA files are supported natively: every maximal run of `A`, `C`, `G`, `T` (case-insensitive) forms a separate word, while header lines (`>`) and ambiguity codes (`N` or any other IUPAC symbol) split regions so no DAW ever crosses a gap.
- **Word collections (`--files`, `--distances`):** plain-text files with one word per row (both LF and CRLF line endings are supported; empty rows are ignored).

### Memory and limits
For each genome pair, working memory is `9N` bytes (`17N` with `--64`), where `N` is the total number of symbols of the two genomes (including reverse complements if `--rc` is set) plus their number of regions plus `1` (input strings excluded). All genomes of a dataset are kept in RAM. Without `--64`, each pair must satisfy `N < 2^31`.

## Test datasets
The folder `data/` provides two complete benchmark datasets from Li et al. (2017) alongside four small word collections. The four word collections and `data/mammalian` are run by `scripts/run_test.sh`:
- `data/ebolaviruses`: ebolavirus genomes;
- `data/mammalian`: mammalian mitochondrial genomes;
- `data/X1.txt`, `data/Y1.txt`, `data/X2.txt`, `data/Y2.txt`: small word collections for `--files` and `--distances`.

## Additional Info
The repository includes `scripts/run_test.sh`, a self-contained script that compiles the binaries via `scripts/build.sh`, runs them on `data/` and collects the results in `test_results/`:
- `--files` on `X1.txt`/`Y1.txt` and on `X2.txt`/`Y2.txt` (`test_results/files_x1_y1/`, `test_results/files_x2_y2/`);
- `--distances` on `X2.txt`/`Y2.txt` and, with `--k 2`, on `X1.txt`/`Y1.txt` (`test_results/distances_x2_y2.txt`, `test_results/distances_x1_y1_k2.txt`);
- `--fasta` on `data/mammalian` and `daw_distance_matrix` for `k = 1, 5, 10` (`test_results/mammalian_statistics/`, `test_results/mammalian_matrices/`).

```bash
chmod +x scripts/run_test.sh
./scripts/run_test.sh
```

The script only runs the programs and saves their output: it does not check that the results are correct. It stops with an error message if a program fails. `test_results/` is deleted and created again at every run.

Shell scripts require execution permissions before running (`chmod +x <script_file_name>`). The repository includes `.gitattributes` to enforce Unix `LF` line endings on all `*.sh` files across Windows and Unix checkouts.

**N.B.:** Without `--resume`, the program refuses to overwrite existing `pair_length_statistics.tsv` or `completed_pairs.tsv` files in the output directory. Move or delete previous outputs, choose a new output directory, or pass `--resume` (keeping the same dataset and `--rc` setting) to continue an interrupted run (existing files are backed up as `*.bak`).

## References
- **[DLT26]** G. Castiglione, S. Mantaci, A. Restivo, G. Romana, M. Sciortino, [Efficient Computation of Discriminative Absent Words for String Collections](https://doi.org/10.1007/978-3-032-28404-4_17), DLT 2026, LNCS 16578, pp. 223–237, Springer, 2026.
- **[SPIRE18]** F. Garofalo, G. Rosone, M. Sciortino, D. Verzotto, [The Colored Longest Common Prefix Array Computed via Sequential Scans](https://doi.org/10.1007/978-3-030-00479-8_13), SPIRE 2018, LNCS 11147, pp. 153–167, Springer, 2018.
- **[KLAA+01]** T. Kasai, G. Lee, H. Arimura, S. Arikawa, K. Park, [Linear-Time Longest-Common-Prefix Computation in Suffix Arrays and Its Applications](https://doi.org/10.1007/3-540-48194-X_17), CPM 2001, LNCS 2089, pp. 181–192, Springer, 2001.
- **[KMP09]** J. Kärkkäinen, G. Manzini, S. J. Puglisi, [Permuted Longest-Common-Prefix Array](https://doi.org/10.1007/978-3-642-02441-2_17), CPM 2009, LNCS 5577, pp. 181–192, Springer, 2009.
- **libsais:** I. Grebnov, [libsais](https://github.com/IlyaGrebnov/libsais), suffix array construction with SA-IS (Apache-2.0).
- **Datasets:** Y. Li, L. He, R. Lucy He, S. S.-T. Yau, [A novel fast vector method for genetic sequence comparison](https://doi.org/10.1038/s41598-017-12493-2), Scientific Reports, 7, 12226, 2017.

## License
The code of this repository is released under the [Apache License 2.0](LICENSE). The folder `libsais/` retains its original license (Apache-2.0, see `libsais/LICENSE.txt`).
