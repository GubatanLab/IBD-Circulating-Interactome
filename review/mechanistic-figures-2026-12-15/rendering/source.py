from pathlib import Path
import numpy as np, pandas as pd, os, sys
W = Path(os.environ["IBD_FIGURE_INPUTS"]).resolve()
if not W.is_dir():
 raise FileNotFoundError("Set IBD_FIGURE_INPUTS to the controlled project root.")
sel={'s':'supplement_consolidated_20261022','p':'figures_1_4_patient_detail_20261022','a':'figure_additions_20261022','d':'downstream_detail_previews_20261022','t':'therapy_mechanisms_revision_20261024','u':'manuscript_supplement_tables_scvi_20261024','v':'manuscript_systems_mechanisms_canonical_20261024','m':'direct_interactome_ml_20261021','f':'figure6_canonical_compact_heatmap_20261024'}
def path(k):
 return W/sel[k]/('tables' if k=='m' else 'source_data')
def dat(k,name,**kwargs):
 return pd.read_csv(next(path(k).glob(name+'.csv*')),**kwargs)
