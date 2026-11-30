import os
from parq import read
import zipfile, pandas as pd
from pathlib import Path
p=Path(__file__).parent
z=zipfile.ZipFile(os.environ.get('TOMATO_ARCHIVE_04','/mnt/data/tomato-clean-04-of-04.zip'))
for name in ['clean/tables/D06/Phenotype_per_Environment.xlsx__SSC.parquet','clean/genotypes/D06_MAGIC_RILs_Genotypes.parquet','clean/tables/D06/Geno_ID.csv.parquet']:
 d=read(z.read(name));print(name,d.shape, d.iloc[:5,:12].to_string(index=False));d.to_csv(p/(Path(name).stem+'.tsv'),sep='\t',index=False)
cols=['source_id','accession_id','trait','unit','measurement_type','value_numeric','environment','year','treatment','source_row','source_file']
d=read(z.read('clean/phenotypes.parquet'),cols); d=d[d.source_id.isin(['D03','D06']) & d.trait.eq('soluble solids Brix')]; print(d.shape,d.head().to_string(index=False));d.to_csv(p/'brix.tsv',sep='\t',index=False)

d=read(z.read('clean/tables/D06/Phenotype_per_Environment.xlsx__fruit_weight.parquet'));d.to_csv(p/'fruit_weight.tsv',sep='\t',index=False)
