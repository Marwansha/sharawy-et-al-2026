import numpy as np
import pandas as pd
import argparse
import scanpy as sc

from pydeseq2.dds import DeseqDataSet, DefaultInference
from pydeseq2.ds import DeseqStats


celltypes = [
    "B.Atypical_memory","B.Naive","B.Switched_memory","B.non_Switched_memory",
    "MAIT","MONO.CD14","MONO.CD16","NK.M.LIKE","NK.brt","NK.dim",
    "T.Activated_MIR155+","T.CD4.CTL","T.CD4.N","T.CD4.TH1_17","T.CD4.TH2",
    "T.CD4.TH17","T.CD4.TH22","T.CD4.Tfh","T.CD8.CM","T.CD8.CM.CCR4",
    "T.CD8.EM","T.CD8.EMRA","T.CD8.N","T.CD8.NKT","T.Reg.KLRB1",
    "T.Reg.Memory","T.Reg.N","T.gd.E","cDC","pDC",
]

conditions = ["COV", "IAV", "NS"]

# ----------------- arguments -----------------
parser = argparse.ArgumentParser(
    description="Run DESeq2 for one (celltype, condition) WITHOUT AGE:SEX."
)
parser.add_argument(
    "-c", "--ct", required=True, type=int,
    help="1-based index into celltypes list",
)
parser.add_argument(
    "-d", "--cond", required=True, type=int,
    help="1-based index into conditions list",
)
args = parser.parse_args()

ct = celltypes[args.ct - 1]
cond = conditions[args.cond - 1]

print(f"Celltype: {ct}, condition: {cond}")
simoa=pd.read_csv("/pasteur/helix/projects/LabExMI/singleCell/V3/scRNA_NS_IAV_COV/results/simoa_MIV3_sc.csv")
simoa=simoa[simoa.IFNA!=0]
simoa["ID_cond"]=simoa.ID2+"_"+simoa.condition
adata=sc.read_h5ad("/pasteur/helix/projects/LabExMI/singleCell/V3/scRNA_NS_IAV_COV/results/11_final_object_annotated/psbulk_replicates/pseudo_bulk_replicate_withmetadata.h5ad")
# ----------------- load / map serology -----------------
df = pd.read_csv(
    "/pasteur/helix/projects/LabExMI/singleCell/serology/"
    "Michael_White/v3_white_61plex_24plex_serologies_and_serostatus_database.tsv",
    sep="\t",
)
df.index = df["SUBJID"]
df["log_CMV_24plex"] = np.log10(df["CMV_QT"] + 1)

all_cols = [
    "24PLEX_NP_QT",
    "24PLEX_RBD_WUHAN_QT",
    "CMV_QT",
    "24PLEX_RBD_OMICRON_QT",
    "FLUA_QT",
]

for z in all_cols:
    print(f"Mapping {z} from serology database.")
    adata.obs[z] = adata.obs["wgs_ID"].map(df[z].to_dict())

adata.obs["log_NP"] = np.log10(adata.obs["24PLEX_NP_QT"].astype(float) + 1)
adata.obs["log_RBD_WUHAN"] = np.log10(
    adata.obs["24PLEX_RBD_WUHAN_QT"].astype(float) + 1
)
adata.obs["log_CMV"] = np.log10(adata.obs["CMV_QT"].astype(float) + 1)
adata.obs["log_RBD_OMICRON"] = np.log10(
    adata.obs["24PLEX_RBD_OMICRON_QT"].astype(float) + 1
)
adata.obs["log_FLUA_QT"] = np.log10(adata.obs["FLUA_QT"].astype(float) + 1)


gene_to_drop = pd.read_csv(
    "/pasteur/helix/projects/LabExMI/singleCell/V3/scRNA_NS_IAV_COV/"
    "results/celltype_genes_todrop.csv"
)


cmv = pd.read_csv("/pasteur/helix/projects/LabExMI/singleCell/V3/scRNA_NS_IAV_COV/results/final_cmv_status_all_v3.csv")
cmv.index=cmv.sample_id
adata.obs["CMV"] = 0

adata.obs.loc[
    adata.obs.sample_id.isin(
        cmv[cmv.cmv_status == 1].sample_id.unique()
    ),
    "CMV",
] = 1

adata.obs["SEX"] = 0
adata.obs.loc[adata.obs.sex == "male", "SEX"] = 1

# ----------------- subset by celltype / condition -----------------
mono = adata[
    (adata.obs.celltype_L2 == ct)
    & (adata.obs.condition == cond)
    & (adata.obs.psbulk_n_cells > 4)
].copy()

# drop genes for this celltype
genes = gene_to_drop[gene_to_drop.celltype == ct].gene.values
mono = mono[:, ~(mono.var.index.isin(genes))].copy()

# ----------------- design formula: NO AGE:SEX -----------------
if cond == "COV":
    # ~ Batch + introns + SEX + AGE + CMV + log_NP + log_RBD_WUHAN
    design_formula = (
        "~ Batch + introns + SEX + AGE + CMV + log_NP + log_RBD_WUHAN"
    )
elif cond == "IAV":
    # ~ Batch + introns + SEX + AGE + CMV + log_FLUA_QT
    design_formula = ("~ Batch + introns + SEX + AGE + CMV + log_FLUA_QT")
else:  # NS
    # ~ Batch + introns + SEX + AGE + CMV
    design_formula = "~ Batch + introns + SEX + AGE + CMV"

dds = DeseqDataSet(
    adata=mono,
    design=design_formula,
    refit_cooks=True,
    n_cpus=6,
    quiet=True,
)
dds.deseq2()

ct_sanitized = ct.replace(" ", "_")

# ----------------- contrasts (no AGE:SEX) -----------------
if cond == "COV":
    # Coefficients:
    # [Intercept, Batch, introns, SEX, AGE, CMV, log_NP, log_RBD_WUHAN]
    contrasts = [
        (np.array([0, 0, 0, 0, 0, 0, 1, 0]), "log_NP"),
        (np.array([0, 0, 0, 0, 0, 0, 0, 1]), "log_RBD_WUHAN"),
        (np.array([0, 0, 0, 0, 1, 0, 0, 0]), "AGE"),
        (np.array([0, 0, 0, 1, 0, 0, 0, 0]), "SEX"),
        (np.array([0, 0, 0, 0, 0, 1, 0, 0]), "CMV"),
    ]

elif cond == "IAV":
    # [Intercept, Batch, introns, SEX, AGE, CMV, log_FLUA_QT]
    contrasts = [
        (np.array([0, 0, 0, 0, 0, 0, 1]), "log_FLUA_QT"),
        (np.array([0, 0, 0, 0, 0, 1, 0]), "CMV"),
        (np.array([0, 0, 0, 0, 1, 0, 0]), "AGE"),
        (np.array([0, 0, 0, 1, 0, 0, 0]), "SEX"),
    ]

else:  # NS
    # [Intercept, Batch, introns, SEX, AGE, CMV]
    contrasts = [
        (np.array([0, 0, 0, 1, 0, 0]), "SEX"),
        (np.array([0, 0, 0, 0, 1, 0]), "AGE"),
        (np.array([0, 0, 0, 0, 0, 1]), "CMV"),
    ]

# ----------------- run contrasts and save -----------------
for contrast_vec, contrast_name in contrasts:
    stat_res = DeseqStats(dds, contrast=contrast_vec,n_cpus=6)
    stat_res.summary()

    results_df = stat_res.results_df.copy()
    results_df["contrast"] = contrast_name
    results_df["celltype"] = ct
    results_df["condition"] = cond

    print(ct, cond, contrast_name)

    out_fn = ("/pasteur/helix/projects/LabExMI/singleCell/V3/scRNA_NS_IAV_COV/results/50_final_deseq_all/min5cells_fix2cmv/"f"{contrast_name}_{ct}_{cond}_deseq2.csv")
    results_df.to_csv(out_fn, index=True)