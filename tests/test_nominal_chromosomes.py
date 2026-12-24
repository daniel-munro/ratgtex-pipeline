"""Check sparse chromosome output through the significant-pair reader."""
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

import pandas as pd
import pyarrow.parquet as pq
import pysam

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
from complete_nominal_chromosomes import complete_partitions


class NominalChromosomeTests(unittest.TestCase):
    def test_sparse_phenotypes(self):
        with tempfile.TemporaryDirectory() as tmp:
            work = Path(tmp)
            bed = work / "selected.bed"
            bed.write_text("#chr\tstart\tend\tphenotype_id\nchr2\t0\t1\tp2\nchr20\t1\t2\tp20\n")
            indexed = pysam.tabix_index(str(bed), preset="bed")
            prefix = work / "test"
            paths = {i: work / f"test.cis_qtl_pairs.chr{i}.parquet" for i in range(1, 21)}
            pair = pd.DataFrame({"phenotype_id": ["p2"], "variant_id": ["v2"], "pval_nominal": [0.001]})
            pair.to_parquet(paths[2])
            complete_partitions(indexed, list(paths.values()))
            # A missing result for a represented chromosome must remain missing.
            self.assertFalse(paths[20].exists())
            self.assertEqual(pq.read_schema(paths[1]), pq.read_schema(paths[2]))
            self.assertEqual(pq.read_metadata(paths[1]).num_rows, 0)

            pair.assign(phenotype_id="p20", variant_id="v20", pval_nominal=0.5).to_parquet(paths[20])
            groups = work / "groups.tsv"
            groups.write_text("p2\tg2\np20\tg20\n")
            perm = work / "perm.tsv"
            perm.write_text("group_id\tpval_nominal_threshold\ng2\t0.01\ng20\t0.01\n")
            output = work / "signif.tsv.gz"
            subprocess.run([sys.executable, ROOT / "scripts/tensorqtl_all_signif.py",
                            perm, prefix, output, "--groups", groups], check=True)
            self.assertEqual(pd.read_table(output).variant_id.tolist(), ["v2"])
