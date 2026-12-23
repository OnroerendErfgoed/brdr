"""Small benchmark baseline for refactors (#497, #454). A script, not a test.

Aligns a fixed synthetic dataset with each processor and prints the best of
``--repeat`` wall-clock times, plus a checksum of the results so a refactor
can show "same results, same speed". Record the output in the PR body before
and after; timings depend on the machine, so compare runs on the same one.

Usage: ``python tools/benchmark.py [--repeat 5] [--size 8]``
"""

import argparse
import hashlib
import platform
import time

from shapely import Polygon, box

from brdr.aligner import Aligner
from brdr.configs import AlignerConfig, ProcessorConfig
from brdr.loader import DictLoader
from brdr.ops import build_processor
from brdr.enums import ProcessorID

DISTANCES = [0.5, 1, 1.5, 2, 3]


def dataset(size: int):
    """A size x size grid of reference boxes, with a slightly off thematic polygon per cell."""
    reference, thematic = {}, {}
    for i in range(size):
        for j in range(size):
            x, y = i * 10, j * 10
            reference[f"r{i}_{j}"] = box(x, y, x + 10, y + 10)
            thematic[f"t{i}_{j}"] = Polygon(
                [
                    (x + 0.2, y + 0.1),
                    (x + 10.4, y + 0.3),
                    (x + 10.2, y + 10.6),
                    (x - 0.3, y + 9.8),
                ]
            )
    return thematic, reference


def run(processor_id: ProcessorID, thematic, reference):
    aligner = Aligner(
        crs="EPSG:31370",
        config=AlignerConfig(max_workers=-1),
        processor=build_processor(processor_id, ProcessorConfig()),
    )
    aligner.load_thematic_data(DictLoader(thematic))
    aligner.load_reference_data(DictLoader(reference))
    start = time.perf_counter()
    results = aligner.process(relevant_distances=DISTANCES).results
    elapsed = time.perf_counter() - start
    digest = hashlib.sha256()
    for tid in sorted(results):
        for rd in sorted(results[tid]):
            digest.update(results[tid][rd]["result"].wkb)
    return elapsed, digest.hexdigest()[:12]


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--repeat", type=int, default=5)
    parser.add_argument("--size", type=int, default=8, help="grid size (size^2 cells)")
    args = parser.parse_args()
    thematic, reference = dataset(args.size)
    print(
        f"python {platform.python_version()}, {len(thematic)} thematic, "
        f"{len(DISTANCES)} distances, best of {args.repeat}"
    )
    print(f"{'processor':<18}{'seconds':>10}  results-checksum")
    for processor_id in ProcessorID:
        runs = [run(processor_id, thematic, reference) for _ in range(args.repeat)]
        checksums = {c for _, c in runs}
        checksum = checksums.pop() if len(checksums) == 1 else "UNSTABLE"
        print(f"{processor_id.name:<18}{min(t for t, _ in runs):>10.3f}  {checksum}")


if __name__ == "__main__":
    main()
