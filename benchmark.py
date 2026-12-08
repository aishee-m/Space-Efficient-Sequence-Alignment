"""Measure peak Python allocations for two alignment implementations."""
import argparse
import gc
from pathlib import Path
import random
import tracemalloc

from classic import fitting_align, local_align
from space_efficient import space_efficient_fitting_align, space_efficient_local_align


ALPHABET = "ABCD"
SIZES = (64, 128, 256, 512, 768)
METHODS = {
    "Fitting": (fitting_align, space_efficient_fitting_align),
    "Local": (local_align, space_efficient_local_align),
}
SCORES = {a: {b: 1 if a == b else -1 for b in ALPHABET + "-"} for a in ALPHABET + "-"}


def peak_allocation(align, left, right):
    gc.collect()
    tracemalloc.start()
    try:
        result = align(left, right, SCORES)
        _, peak = tracemalloc.get_traced_memory()
    finally:
        tracemalloc.stop()
    return result[0], peak / 1024


def save_chart(mode, measurements, destination):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(figsize=(8.4, 4.6), layout="constrained")
    axes.set_title(f"{mode} alignment", loc="left", fontsize=19, fontweight="bold")
    axes.set_xlabel("Symbols per input string")
    axes.set_ylabel("Peak Python allocations (KiB, log scale)")
    axes.set_xscale("log", base=2)
    axes.set_yscale("log", base=2)
    axes.set_xticks(SIZES, [str(size) for size in SIZES])
    axes.grid(axis="y", color="#d6dfe9", linewidth=0.8)
    axes.spines[["top", "right"]].set_visible(False)

    for column, color, label in (
        (1, "#9e442b", "Full-table dynamic programming"),
        (2, "#245f9a", "Rolling scores + Hirschberg"),
    ):
        axes.plot(SIZES, [row[column] for row in measurements],
                  marker="o", linewidth=2.4, color=color, label=label)
    axes.legend(frameon=False, loc="upper left")
    fig.savefig(destination / f"{mode.lower()}.png", dpi=150)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=Path(__file__).resolve().parent)
    args = parser.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)

    rng = random.Random(466)
    inputs = {
        size: tuple("".join(rng.choices(ALPHABET, k=size)) for _ in range(2))
        for size in SIZES
    }
    print("Mode     Symbols   Full table (KiB)  Rolling + Hirschberg (KiB)")
    for mode, (classic, efficient) in METHODS.items():
        measurements = []
        for size, (left, right) in inputs.items():
            classic_score, classic_peak = peak_allocation(classic, left, right)
            efficient_score, efficient_peak = peak_allocation(efficient, left, right)
            if classic_score != efficient_score:
                raise ValueError(f"{mode} scores differ at input length {size}.")
            measurements.append((size, classic_peak, efficient_peak))
            print(f"{mode:7} {size:8d} {classic_peak:18.2f} {efficient_peak:28.2f}", flush=True)
        save_chart(mode, measurements, args.output_dir)


if __name__ == "__main__":
    main()
