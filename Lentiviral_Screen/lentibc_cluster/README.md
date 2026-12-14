# Nfkb-Clot-Analysis
Code base for analysis of NF-kB and receptor pathways LUAD study by Krause*, Chan* et. al. 

_Requirements_: SCANPY, AnnData, Scipy

_Note_: This specific analysis was run on an Intel MacPro 64-bit machine.

## Part 1 - Processing of 10x Single Cell Mouse Sequencing Data (recommended to run these in the order shown).

All generated sequencing data and count matrices are available at the NCBI Gene-Expression Omnibus under accession record GSExxxxxx. Run in the order shown.

**_preprocess_** - Contains the scripts to run Picard on the possorted_genome_bam.bam file from CellRanger outputs (these must be regenerated individually from source files per GEO policy). Run on each lane individually.

Steps to regenerate the barcodes (assumes there is a SLURM HPC):

0. Inputs per library
You need one final.bam per 10x library, made from that library's Cell Ranger possorted_genome_bam.bam with getunmappedreads.sh:
- It runs picard FilterSamReads ... JAVASCRIPT_FILE=script.js and then samtools index. script.js selects the cassette-containing unmapped reads.
- Each library also needs its own Cell Ranger outs/filtered_feature_matrix/barcodes.tsv.gz. Do not use the raw folder's file of the same name.

1. Copy the lentibc_cluster/ directory to the cluster

2. Environment
conda env create -f environment.yml && conda activate lentibc   # includes samtools, or module load samtools
python run_tests.py                                             # expect ALL PASSED
python -c "from lentibc.provenance import code_fingerprint as f; print(f())"   # expect db7764745933fcc1a51870c7ca243ea9
- The fingerprint check is what makes this the Nov 11 code, not just version 0.4.1.
- Some ._* files from macOS can change the fingerprint. If it doesn't match, check for those first.

3. Edit run_lentibc.sbatch
- Set the partition (defq is your cluster's name).
- Set ENV_BIN to the new environment's bin. The default points at part2a-depertpy.
- Uncomment and edit --mail-user if you want mail. The export has it commented out.
- Memory is 96 GB and time is 8 h, which is generous. The README says a full run takes about an hour.

4. Smoke test on the login node (about 2–3 min)
python -m lentibc --bam /path/final.bam --hashes data/barcodes.csv \
  --whitelist /path/barcodes.tsv.gz --limit 20000000 --nproc 6 --out out_test

5. Full run, once per library
BAM=/path/LibraryX/final.bam WHITELIST=/path/LibraryX/barcodes.tsv.gz OUT=out_LibX sbatch run_lentibc.sbatch
- Make sure to edit the parameters for your cluster in run_lentibc.sbatch
- The job runs the tests, parses the BAM, saves molecules.pkl.gz and then calls.
- If you rerun with a different cell list, set CACHE=out_LibX/molecules.pkl.gz and the BAM is skipped.

6. Check the output
- In out_LibX/run_info.json, code_fingerprint should equal the expected value, and the BAM size and cell-list checksum should be the right ones.
- Compare the calls against your previous run with python examples/compare_runs.py out_final out_LibX.
- The VERIFY.md test, rerunning from saved molecules, reproduced clone_calls.csv (2,062 rows) and cell_calls.csv (9,206 rows) exactly.

7. Attach to AnnData
from lentibc.obs import add_to_adata
add_to_adata(adata, "out_LibX", counts=False)
Then filter (e.g., lenti_call == "singlet" and lenti_top_umi >= 10, as in Lentimix_all).
