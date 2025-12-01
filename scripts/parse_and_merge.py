import pandas as pd
from bam_utils import mapping2histograms

dfs = [mapping2histograms(bam_path) for bam_path in snakemake.input]
full_df = pd.concat(dfs)
full_df.to_pickle(snakemake.output)