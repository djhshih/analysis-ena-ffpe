import polars as pl
import os
import glob

sd_paths = glob.glob("../../ffpe-snvf/sobdetector/*/*.sobdetector.snv")

for path in sd_paths:
    print(f"Processing: {os.path.basename(path)}")
    
    df = pl.read_csv(path, separator="\t", infer_schema_length=10000)
    artifacts = df.filter(pl.col("artiStatus") == "artifact")
    snv = df.filter(pl.col("artiStatus") == "snv")
    
    dirname = os.path.dirname(path)
    basename = os.path.basename(path).strip(".snv")
    
    artifacts.write_csv(f"{dirname}/{basename}.artifacts.snv", separator="\t")
    snv.write_csv(f"{dirname}/{basename}.filtered.snv", separator="\t")
    
print("\nDone.")
