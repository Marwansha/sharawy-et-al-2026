#!/bin/bash
################################################################################
# QTL mapping from WGS genotypes and single-cell pseudobulk phenotypes
# (simplified overview: paths, SLURM settings and file bookkeeping omitted)
#
# Five scripts run in this order:
#   1. PCs.R              -> principal components of each phenotype matrix
#   2. MatrixEQTL_core.R  -> tests every variant near every feature (association)
#   3. Susie_core.R       -> fine-maps the associations (which variants, how many signals)
#   4. computeFDR_core.R  -> estimates FDR by comparing observed vs permuted data
#   5. aggregate_credible_sets.py -> groups the credible sets of all analyses into
#                            independent signals per gene, with one lead SNP each
#
# Software: PCAForQTL, MatrixEQTL, susieR (SuSiE), R / data.table; Python (pandas, networkx)
#
# THE SAME PIPELINE WAS APPLIED TO DIFFERENT PHENOTYPE MATRICES
# -----------------------------------------------------------------------------
#  Grouping of cells (one matrix, one QTL map each):
#     - cell type (L2) x condition (NS, IAV, COV)
#     - lineage (L1)   x condition (NS, IAV, COV)
#
#  Phenotype in the matrix (donors x features):
#     - gene expression (logCPM)                               -> eQTL
#     - log fold change of the response, IAV / NS or COV / NS  -> response eQTL
#     - weighted UTR index (WUI, from 0 to 1, see WUI script)  -> isoform-usage QTL
#
#  Only the input matrix (and the PCs computed from it) changes.
#  Steps 1 to 4 are identical for every analysis; step 5 pools all of them.
################################################################################


################################################################################
# STEP 0 - INPUTS
################################################################################
# Genotypes (WGS)     : one variant x donor matrix per chromosome + variant positions
# Phenotype matrix    : donors x features (genes), one matrix per analysis above
# Feature annotation  : chromosome, start and end of each feature
# Covariates          : per donor, the PCs from step 1 and the sequencing batch


################################################################################
# STEP 1 - PCs.R : PRINCIPAL COMPONENTS OF THE PHENOTYPE MATRIX
################################################################################
# What the script does:
#   Expression is driven by many hidden factors (cell composition, technical
#   noise, ...). To remove them, the script summarizes each phenotype matrix by
#   its principal components, which are then used as covariates in the QTL model.
#   For each matrix it:
#     - arranges the data as donors x features and drops features with no variance
#     - runs a PCA on centered and scaled data (prcomp)
#     - picks the number of informative PCs with the elbow method (PCAForQTL)
#     - saves the first 15 PCs per donor, with the elbow value
# Run on every matrix: per cell type x condition, per lineage x condition, and
# on the log fold change matrices (IAV / NS, COV / NS).
Rscript PCs.R


################################################################################
# STEP 2 - MatrixEQTL_core.R : ASSOCIATION BETWEEN VARIANTS AND FEATURES
################################################################################
# What the script does:
#   For one matrix and one chromosome, it asks, for every feature, whether the
#   genotype of each nearby variant is associated with the feature across donors.
#     - keeps donors that have genotypes, phenotypes and covariates
#     - for each feature, applies an inverse rank transformation across donors
#       (values are ranked and mapped onto a normal distribution)
#     - tests every variant within 200 kb of the feature with a linear model:
#           feature  ~  genotype  +  PCs  +  batch
#     - reports the effect size, test statistic and p-value of every variant-
#       feature pair, and the best p-value for each feature
#   It is run once on the real data (perm 0) and on up to 100 permutations
#   (perm 1-100). In a permutation the donor labels of the genotypes are
#   shuffled, which breaks any true genotype-phenotype link but keeps the LD
#   structure; these runs show what results look like when there is no real QTL.
Rscript MatrixEQTL_core.R \
    --feature_file   ${PHENOTYPE_MATRIX} \
    --feature_annot  ${FEATURE_ANNOTATION} \
    --predictor_file ${GENOTYPES_CHR} \
    --covariate_file ${PCS_AND_BATCH} \
    --dist 200000 --pvalue 1 \
    --perm ${PERM}                 # 0 = observed, 1..100 = permutations
# Output: best p-value per feature for every permutation; full variant-by-
#         feature statistics for the real data (perm 0) and the first permutation


################################################################################
# STEP 3 - Susie_core.R : FINE-MAPPING OF THE ASSOCIATIONS
################################################################################
# What the script does:
#   Many neighbouring variants are correlated (LD), so a strong association is
#   shared by a whole region and does not tell which variant is causal. SuSiE
#   uses the association statistics and the LD between variants to estimate,
#   for each feature:
#     - how many independent signals exist (up to 10)
#     - for each signal, the probability that each variant is the causal one
#       (posterior inclusion probability, PIP)
#     - a 95% credible set: the smallest group of variants that contains the
#       causal variant with 95% probability
#     - a log Bayes factor (lbf) measuring how strong each signal is
#   Inputs are the z-scores from step 2 (z = sign(beta) * |qnorm(p / 2)|) and the
#   genotype correlation across donors. Only features with more than 50 variants
#   in the 200 kb window are analysed. Each variant is assigned to the signal
#   where its PIP is highest. Credible sets with low purity (minimum absolute
#   correlation within the set below 0.5) are dropped by SuSiE.
#   Run on the real data (perm 0) and on the first permutation (perm 1).
Rscript Susie_core.R \
    --summary_stats_file ${ASSOC} \
    --predictor_file ${GENOTYPES_CHR} \
    --cis_dist 200000 --min_nb_in_window 50 \
    --susie_coverage 0.95 --n_pred_max 10


################################################################################
# STEP 4 - computeFDR_core.R : FALSE DISCOVERY RATE, CREDIBLE SETS, INDEX VARIANTS
################################################################################
# What the script does:
#   Decides which signals are real. A signal is one SuSiE component of one
#   feature, represented by its top variant.
#     - signals from the real and the permuted data are pooled and ranked by lbf
#       (signals from fits that did not converge get lbf = 0)
#     - at each lbf threshold:
#           FDR = (permuted signals above it) / (real signals above it)
#       i.e. how many "discoveries" would also appear by chance
#     - the effective number of independent tests per feature (Neff) is estimated
#       from the best p-values of the 100 permutations; it can be used to
#       stratify the FDR, but this was not the default
#   Finally it writes, for every signal: its FDR, its 95% credible set with the
#   total probability of the set, and its index variant (top PIP variant).
#   Signals are then selected with an FDR threshold (5%).
Rscript computeFDR_core.R


################################################################################
# STEP 5 - aggregate_credible_sets.py : INDEPENDENT SIGNALS ACROSS ALL ANALYSES
################################################################################
# What the script does:
#   Steps 1-4 give credible sets separately for every cell type x condition x
#   QTL type (expression, response, UTR-isoform usage). The same genetic signal
#   is therefore found many times, with slightly different credible sets and
#   lead variants. This step reads all credible sets together for each gene and then 
#    groups the ones that point to the same signal.
#     1. Credible sets: every credible set is identified by cell type, condition,
#        QTL type and SuSiE component; its variants, best and summed PIP and best
#        p-value are recorded.
#     2. Graph: each credible set is a node. Two credible sets from DIFFERENT
#        contexts (cell type, condition or QTL type) are linked if they share
#        variants and the shared variants make up at least 50% of the smaller set.
#        Credible sets of the same context are never linked: different components
#        of one context are different signals.
#     3. Signals: connected groups of credible sets are the independent signals
#        of the gene, numbered by their total PIP.
#     4. Lead variant of each signal: the variant with the highest summed PIP over
#        the signal's credible sets. It is kept as lead if it belongs to enough of
#        these credible sets,but for cases where a highest summed PIP over some nodes 
#        is missing from many othe nodes credible sets (for 3 or more sets: at least 
#       the number expected in 99% of cases if each set contains the causal variant with 
#       probability 0.95,binomial test). Otherwise the lead of a signal is the variant shared by most credible
#        sets (ties broken by PIP) and the signal is flagged "lead_was_replaced". in short words the lead snp 
#       for a signal is the highest PIP across nodes or the ones most shared across nodes.
#     5. Output, one row per credible set: signal ID, lead variant, and the effect
#        size, p-value, standard error, R2 and PIP of the lead variant in that
#        context. If the lead variant is not in the credible set data of that context,
#        flagged in the ("fallback_snp_used") column.
#   This gives a single list of independent signals per gene, so that sharing of
#   genetic effects across cell types, conditions and QTL types can be counted
#   using one lead variant per signal.

cat > aggregate_credible_sets.py <<'PYEOF'
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import seaborn as sns
import networkx as nx
import os
from tqdm import tqdm
from scipy.stats import binom

# ── load the credible sets of all cell types, conditions and QTL types ───────
Assoc_CS = pd.read_csv("CredibleSets_combined_allConditions.txt.gz")
rename_map = {
    'NK.cells'      : 'NK_cells',
    'CD4.cells'     : 'CD4_cells',
    'CD8.cells'     : 'CD8_cells',
    'B.cells'       : 'B_cells',
    'Myeloid.cells' : 'Myeloid_cells'
}
Assoc_CS['celltype'] = Assoc_CS['celltype'].replace(rename_map)
# split the variant ID into chromosome, position, reference and alternative allele
split_data = Assoc_CS['snps'].str.extract(r'(?P<chr>[^:]+):(?P<pos>[^_]+)_(?P<ref>[^/]+)/(?P<alt>.+)')
Assoc_CS = pd.concat([Assoc_CS, split_data], axis=1)
Assoc_CS.pos = Assoc_CS.pos.astype(float)

CS_COLS      = ['celltype', 'condition', 'eqtl_type', 'top_component']
CONTEXT_COLS = ['celltype', 'condition', 'eqtl_type']
OUTPUT_DIR   = "aggregated_credible_sets"
FIG_DIR      = f"{OUTPUT_DIR}/figures"
os.makedirs(FIG_DIR, exist_ok=True)
os.makedirs(f"{OUTPUT_DIR}/", exist_ok=True)

STAT_COLS = ['snps', 'statistic', 'pvalue', 'beta', 'se', 'R2',
             'pip_top_component', 'pos']


# ═══════════════════════════════════════════════════════════════════════════════
# CORE FUNCTION
# ═══════════════════════════════════════════════════════════════════════════════

def process_gene(gene_df, gene_name, save_fig=True):

    # ── step 1: CS info ───────────────────────────────────────────────────────
    cs_info = (gene_df
               .groupby(CS_COLS)
               .agg(
                   snp_set   = ('snps', set),
                   n_snps    = ('snps', 'nunique'),
                   best_pip  = ('pip_top_component', 'max'),
                   total_pip = ('pip_top_component', 'sum'),
                   best_pval = ('pvalue', 'min'),
               )
               .reset_index())

    # ── step 2: graph ─────────────────────────────────────────────────────────
    G = nx.Graph()
    G.add_nodes_from(cs_info.index)
    for i in range(len(cs_info)):
        for j in range(i + 1, len(cs_info)):
            if all(cs_info.iloc[i][c] == cs_info.iloc[j][c] for c in CONTEXT_COLS):
                continue
            set_i  = cs_info.iloc[i]['snp_set']
            set_j  = cs_info.iloc[j]['snp_set']
            shared = set_i & set_j
            if shared:
                overlap = len(shared) / min(len(set_i), len(set_j))
                if overlap >= 0.5:
                    G.add_edge(i, j, n_shared=len(shared), overlap=overlap)

    # ── step 3: components → signal_id ───────────────────────────────────────
    components = sorted(
        nx.connected_components(G),
        key=lambda c: cs_info.loc[list(c), 'total_pip'].sum(),
        reverse=True
    )
    cs_info['signal_id'] = 0
    for sig_id, comp in enumerate(components, start=1):
        cs_info.loc[list(comp), 'signal_id'] = sig_id

    # ── step 4: annotate all rows ─────────────────────────────────────────────
    gene_sig = gene_df.merge(cs_info[CS_COLS + ['signal_id']], on=CS_COLS)

    # ── step 5: lead SNP per signal ───────────────────────────────────────────
    signal_leads = []
    for sig_id, sig_cs in cs_info.groupby('signal_id'):
        n_cs     = len(sig_cs)
        sig_rows = gene_sig[gene_sig['signal_id'] == sig_id]

        pip_scores      = sig_rows.groupby('snps')['pip_top_component'].sum()
        pip_snp         = pip_scores.idxmax()
        pip_score       = pip_scores.max()
        n_cs_with_pip   = sig_cs['snp_set'].apply(lambda s: pip_snp in s).sum()
        pct_cs_with_pip = n_cs_with_pip / n_cs
        pip_in_all      = (n_cs_with_pip == n_cs)

        all_snps        = set().union(*sig_cs['snp_set'])
        snp_counts      = {s: sig_cs['snp_set'].apply(lambda x: s in x).sum()
                           for s in all_snps}
        max_share       = max(snp_counts.values())
        top_shared_snps = [s for s, cnt in snp_counts.items() if cnt == max_share]
        tie_flag        = len(top_shared_snps) > 1
        most_shared_snp   = pip_scores.reindex(top_shared_snps).idxmax()
        most_shared_count = snp_counts[most_shared_snp]

        if n_cs < 3:
            pct_thresh    = 1.0
            lead_snp      = pip_snp
            lead_replaced = False
        else:
            k_thresh   = binom.ppf(0.01, n_cs, 0.95)
            pct_thresh = k_thresh / n_cs
            if pct_cs_with_pip >= pct_thresh:
                lead_snp      = pip_snp
                lead_replaced = False
            else:
                lead_snp      = most_shared_snp
                lead_replaced = (lead_snp != pip_snp)

        signal_leads.append({
            'signal_id'            : sig_id,
            'n_CS'                 : n_cs,
            'top_pip_snp'          : pip_snp,
            'top_pip_score'        : round(pip_score, 3),
            'n_CS_with_pip_snp'    : n_cs_with_pip,
            'pct_CS_with_pip'      : round(pct_cs_with_pip * 100, 1),
            'pip_snp_in_all_CS'    : pip_in_all,
            'pct_thresh_used'      : round(pct_thresh * 100, 1),
            'most_shared_snp'      : most_shared_snp,
            'n_CS_with_shared_snp' : most_shared_count,
            'pct_CS_shared'        : round(most_shared_count / n_cs * 100, 1),
            'shared_snp_tie'       : tie_flag,
            'lead_snp'             : lead_snp,
            'lead_was_replaced'    : lead_replaced,
        })

    signal_leads_df = pd.DataFrame(signal_leads)
    any_replaced    = signal_leads_df['lead_was_replaced'].any()

    # ── step 6: CS-shaped output ──────────────────────────────────────────────
    # Base: one row per (celltype, condition, eqtl_type, top_component)
    # i.e. cs_info shape — this is the skeleton
    result = cs_info[CS_COLS + ['signal_id', 'snp_set', 'n_snps',
                                 'best_pip', 'total_pip', 'best_pval']].copy()

    # Attach signal-level metadata (lead_snp, top_pip_snp, etc.)
    result = result.merge(
        signal_leads_df[['signal_id', 'lead_snp', 'top_pip_snp',
                          'most_shared_snp', 'lead_was_replaced',
                          'n_CS', 'pct_CS_shared', 'pip_snp_in_all_CS',
                          'pct_thresh_used', 'shared_snp_tie']],
        on='signal_id', how='left'
    )

    # ── lead SNP stats per context ────────────────────────────────────────────
    # Look up beta/pvalue/se/R2 etc. for the lead SNP in each CONTEXT_COLS
    # (ignoring top_component so a lead from component=1 fills component=2 too)
    lead_stats = (
        gene_df[gene_df['snps'].isin(signal_leads_df['lead_snp'].unique())]
        .sort_values('pip_top_component', ascending=False)
        [CONTEXT_COLS + STAT_COLS]
        .drop_duplicates(subset=CONTEXT_COLS + ['snps'])
    )

    result = result.merge(
        lead_stats.rename(columns={'snps': 'lead_snp'}),
        on=CONTEXT_COLS + ['lead_snp'],
        how='left'
    )
    # 'snps' column = lead_snp for clarity
    result['snps'] = result['lead_snp']

    # ── fallback: lead SNP not tested in this context → use CS top-PIP SNP ───
    missing_mask = result['pvalue'].isna()
    if missing_mask.any():
        print(f"⚠  {missing_mask.sum()} CS row(s) — lead SNP absent from context "
              f"→ using CS top-PIP SNP as fallback")

        # top-PIP SNP stats per CS (from raw input)
        fallback_stats = (
            gene_df
            .sort_values('pip_top_component', ascending=False)
            .drop_duplicates(subset=CS_COLS)          # best row per CS
            [CS_COLS + STAT_COLS]
            .rename(columns={'snps': 'fallback_snp'})
        )

        stat_cols_no_snps = [c for c in STAT_COLS if c != 'snps'
                             and c in result.columns]

        ok_rows      = result[~missing_mask].copy()
        ok_rows['fallback_snp']      = np.nan
        ok_rows['fallback_snp_used'] = False

        missing_rows = (result[missing_mask]
                        .drop(columns=stat_cols_no_snps + ['snps'], errors='ignore')
                        .copy())
        missing_rows = missing_rows.merge(fallback_stats, on=CS_COLS, how='left')
        missing_rows['snps']              = missing_rows['fallback_snp']
        missing_rows['fallback_snp_used'] = True

        result = (pd.concat([ok_rows, missing_rows], ignore_index=True)
                    .sort_values(CS_COLS)
                    .reset_index(drop=True))
    else:
        result['fallback_snp']      = np.nan
        result['fallback_snp_used'] = False

    # ── sanity check ──────────────────────────────────────────────────────────
    still_missing = result['pvalue'].isna()
    if still_missing.any():
        print(f"❌  {still_missing.sum()} row(s) still missing stats after fallback")
        print(result.loc[still_missing, CS_COLS + ['lead_snp', 'signal_id']]
              .to_string(index=False))

    # ── duplicate_signal_in_context flag ─────────────────────────────────────
    # True when a context has ≥2 CS assigned to the SAME signal_id
    sig_counts_per_context = (result
                               .groupby(CONTEXT_COLS + ['signal_id'])
                               ['top_component'].transform('count'))
    result['duplicate_signal_in_context'] = sig_counts_per_context > 1

    # rank of each CS within its (context, signal) group — useful for sorting
    result['cs_rank_in_signal'] = (result
                                    .sort_values('best_pip', ascending=False)
                                    .groupby(CONTEXT_COLS + ['signal_id'])
                                    .cumcount() + 1)

    # ── cross-context summary columns ─────────────────────────────────────────

    result['eqtl_types_detected'] = (
        result.groupby(['lead_snp'])['eqtl_type']
        .transform(lambda x: '|'.join(sorted(x.unique())))
    )
    result['n_eqtl_types'] = (
        result.groupby(['lead_snp'])['eqtl_type']
        .transform('nunique')
    )
    result['n_contexts_with_signal'] = (
        result.groupby(['lead_snp'])['celltype']
        .transform('count')
    )
    # ── step 7: figures ───────────────────────────────────────────────────────
    sig_metadata = {
        row['signal_id']: {'lead': row['lead_snp'], 'pip': row['top_pip_snp']}
        for _, row in signal_leads_df.iterrows()
    }

    if save_fig:
        # network figure of the credible sets and their overlaps
        # (plot_network_comparison is defined elsewhere in the notebook)
        # plot_network_comparison(G, cs_info, sig_metadata, gene_name)

        gene_plot = gene_sig.copy()
        gene_plot['-log10p'] = -np.log10(gene_plot['pvalue'])
        best_per_snp = (gene_plot
                        .sort_values('-log10p', ascending=False)
                        .drop_duplicates('snps'))

        n_signals  = signal_leads_df['signal_id'].nunique()
        sig_colors = dict(zip(
            sorted(signal_leads_df['signal_id'].unique()),
            sns.color_palette('tab10', n_signals)
        ))

        fig, ax = plt.subplots(figsize=(14, 5))
        ax.scatter(gene_plot['pos'], gene_plot['-log10p'],
                   color='#cccccc', s=12, alpha=0.4,
                   edgecolors='none', zorder=2)

        for _, row in signal_leads_df.iterrows():
            col      = sig_colors[row['signal_id']]
            pip_rows = gene_plot[gene_plot['snps'] == row['top_pip_snp']]
            if not pip_rows.empty:
                ax.scatter(pip_rows['pos'], pip_rows['-log10p'],
                           color=col, s=45, alpha=0.9,
                           edgecolors='white', linewidths=0.4, zorder=4)
                best = best_per_snp[
                    best_per_snp['snps'] == row['top_pip_snp']].iloc[0]
                ax.annotate(f"● {row['top_pip_snp']}",
                            xy=(best['pos'], best['-log10p']),
                            xytext=(0, 12), textcoords='offset points',
                            fontsize=6, color=col, fontweight='bold',
                            ha='center',
                            arrowprops=dict(arrowstyle='->', color=col, lw=0.7))

            if row['lead_was_replaced']:
                sh_rows = gene_plot[gene_plot['snps'] == row['most_shared_snp']]
                if not sh_rows.empty:
                    ax.scatter(sh_rows['pos'], sh_rows['-log10p'],
                               color=col, s=80, alpha=0.9,
                               marker='D', edgecolors='black',
                               linewidths=0.5, zorder=5)
                    best2 = best_per_snp[
                        best_per_snp['snps'] == row['most_shared_snp']].iloc[0]
                    ax.annotate(
                        f"◆ {row['most_shared_snp']}\n"
                        f"({row['pct_CS_shared']}% of CS)",
                        xy=(best2['pos'], best2['-log10p']),
                        xytext=(0, -28), textcoords='offset points',
                        fontsize=6, color=col, fontstyle='italic',
                        ha='center',
                        arrowprops=dict(arrowstyle='->', color=col,
                                        lw=0.7, linestyle='dashed'))

        sig_handles = [mpatches.Patch(fc=sig_colors[s], ec='none',
                                       label=f'Signal {s}')
                       for s in sorted(sig_colors)]
        pip_h = plt.Line2D([0], [0], marker='o', color='none',
                           markerfacecolor='grey', markersize=7,
                           label='top PIP SNP (●)')
        sh_h  = plt.Line2D([0], [0], marker='D', color='none',
                           markerfacecolor='grey', markersize=7,
                           markeredgecolor='black',
                           label='most shared — replacement (◆)')
        handles = sig_handles + [pip_h] + ([sh_h] if any_replaced else [])

        ax.legend(handles=handles, fontsize=7, frameon=False, loc='upper left')
        ax.set_xlabel('Genomic position', fontsize=10)
        ax.set_ylabel('-log10(p-value)', fontsize=10)
        replaced_str = ' ⚠ replacement used' if any_replaced else ''
        ax.set_title(
            f'{gene_name} — {n_signals} independent signals{replaced_str}',
            fontsize=10)
        ax.tick_params(axis='x', rotation=90)
        plt.tight_layout()
        #plt.savefig(f'{FIG_DIR}/{gene_name}_signals.png',bbox_inches='tight', dpi=150)
        plt.show()

    return result, signal_leads_df


# ═══════════════════════════════════════════════════════════════════════════════
# RUN ON ALL GENES
# ═══════════════════════════════════════════════════════════════════════════════
all_results  = []
all_leads    = []
failed_genes = []
genes = Assoc_CS['featureID'].unique()
print(f"\nProcessing {len(genes)} genes...\n")

for gene in tqdm(genes, desc='genes'):
    try:
        gene_df = Assoc_CS[Assoc_CS['featureID'] == gene].copy()
        if len(gene_df) < 2:
            print(f"  ⚠ {gene}: only {len(gene_df)} row(s), skipping")
            continue
        result, leads = process_gene(gene_df, gene, save_fig=True)
        result['featureID'] = gene
        leads['featureID']  = gene
        all_results.append(result)
        all_leads.append(leads)
    except Exception as e:
        failed_genes.append({'gene': gene, 'error': str(e)})
        print(f"  ❌ {gene}: {e}")
        continue

# ── combine ───────────────────────────────────────────────────────────────────
results_all = pd.concat(all_results, ignore_index=True)
leads_all   = pd.concat(all_leads,   ignore_index=True)

# ── save ──────────────────────────────────────────────────────────────────────
results_all.to_csv(f'{OUTPUT_DIR}/all_genes_results.csv',  index=False)
leads_all.to_csv(  f'{OUTPUT_DIR}/all_genes_leads.csv',    index=False)
if failed_genes:
    pd.DataFrame(failed_genes).to_csv(
        f'{OUTPUT_DIR}/failed_genes.csv', index=False)
PYEOF
python3 aggregate_credible_sets.py
# Output:
#   - all_genes_results.csv : every credible set, with its signal, lead variant and flags
#   - all_genes_leads.csv   : one row per independent signal, with how the lead was chosen
#   - failed_genes.csv      : genes where the aggregation failed, if any
#   - one figure per gene: -log10 p-values along the region, with the signals,
#     their top-PIP variants and any replaced lead variants highlighted
