# Space-Efficient Sequence Alignment

I built this project with Chun Feng to see how much memory we could save when aligning two sequences. We compared full-table dynamic programming with an approach that finds the match boundaries using two columns, then reconstructs the alignment using Hirschberg’s algorithm.

## Fitting and local alignment

- **Fitting alignment** matches the entire query against a portion of the reference.
- **Local alignment** finds the best-matching regions within both inputs.

For each mode, the command-line program can run the full-table or space-efficient implementation and print the alignment score and aligned strings.

## Memory comparison

I measured peak Python allocations with `tracemalloc` using the same seeded synthetic inputs for both implementations. Each pair contained strings of the same length. The benchmark checked that the two scores agreed before plotting a result.

| Mode at 768 symbols per string | Full table (KiB) | Rolling scores + Hirschberg (KiB) |
| --- | ---: | ---: |
| Fitting | 16,307.54 | 117.21 |
| Local | 10,500.24 | 73.91 |

| Fitting alignment | Local alignment |
| --- | --- |
| ![Fitting alignment peak Python allocations from 64 to 768 symbols](fitting.png) | ![Local alignment peak Python allocations from 64 to 768 symbols](local.png) |

The full-table implementation stores a score and a traceback direction for every cell. The space-efficient version uses rolling score columns to locate the boundaries and recomputes parts of the scoring table during traceback. The charts report Python allocations for these inputs. They use a logarithmic memory axis.

## Run it

From the project directory, run either implementation on a bundled example. Use `--mode fitting` to switch modes or `--data 0` through `--data 9` to choose a sample.

```sh
python main.py --type classic --mode local --data 0
python main.py --type space_efficient --mode local --data 0
```

The aligner and tests use the Python standard library. The plotting step also uses Matplotlib.

```sh
python -m unittest discover -s tests -v
python -m pip install matplotlib
python benchmark.py
```

## Correctness checks

Local alignment can restart inside the input when an earlier prefix lowers the score. The regression test checks that `XAB` and `YAB` recover the matching substring `AB` with a score of 2. I compare both implementations across **23,814** combinations of short synthetic strings, alignment modes, and scoring schemes. I also check that each reconstructed alignment produces the reported score.

Developed collaboratively by Aishee Mondal and Chun Feng for CS 466. [Original project](https://github.com/aisheem2/CS466-project)
