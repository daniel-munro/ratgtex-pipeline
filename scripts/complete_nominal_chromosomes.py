"""Write zero-row nominal partitions for chromosomes absent from the phenotype BED."""

from pathlib import Path
import subprocess
import sys

import pyarrow.parquet as pq


def complete_partitions(bed, outputs):
    # TensorQTL writes only chromosomes represented in its selected BED.
    chroms = subprocess.check_output(["tabix", "-l", bed], text=True).splitlines()
    paths = {path.stem.rsplit(".", 1)[-1]: path for path in outputs}
    if not chroms or set(chroms) - paths.keys():
        raise ValueError(f"Unexpected phenotype chromosomes in {bed}: {chroms}")

    absent = paths.keys() - set(chroms)
    if absent:
        # Keep the actual TensorQTL column types. Snakemake still requires every
        # populated chromosome to be produced by the mapper itself.
        schema = pq.read_schema(paths[chroms[0]]).remove_metadata()
        for chrom in sorted(absent):
            pq.write_table(schema.empty_table(), paths[chrom])


if __name__ == "__main__":
    complete_partitions(sys.argv[1], [Path(path) for path in sys.argv[2:]])
