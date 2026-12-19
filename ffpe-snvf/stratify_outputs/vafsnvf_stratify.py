import polars as pl
import os
import glob

sd_paths = sorted(glob.glob("../../ffpe-snvf/vafsnvf/*/*.vafsnvf.snv"))

for path in sd_paths:
    print(f"Processing: {os.path.basename(path)}")
    
    df = pl.read_csv(path, separator="\t", infer_schema_length=10000, null_values="NA").with_columns(pl.col("VAFF").cast(float))
    
    artifacts = df.filter(pl.col("VAFF") < 0.05)
    snv = df.filter((pl.col("VAFF") >= 0.5) | pl.col("VAFF").is_null() | pl.col("VAFF").is_nan())
    
    dirname = os.path.dirname(path)
    basename = os.path.basename(path).strip(".snv")
    
    artifacts.write_csv(f"{dirname}/{basename}.artifacts.snv", separator="\t")
    snv.write_csv(f"{dirname}/{basename}.filtered.snv", separator="\t")
    
print("\nDone.")
