"""
ALS02b Peak-Gene Correlation (SLURM Array Job version)

Usage:
  Single cell type:  python ALS02b_peaks2target_allcorr.py          # uses SLURM_ARRAY_TASK_ID
  Specific index:    python ALS02b_peaks2target_allcorr.py 3        # cell type index 3
  Merge all results: python ALS02b_peaks2target_allcorr.py merge    # combine per-CT outputs
"""
import sys
import os
import gc
import numpy as np
import pandas as pd
from scipy.stats import rankdata
from scipy.stats import t as t_dist
from statsmodels.stats.multitest import multipletests
from concurrent.futures import ThreadPoolExecutor

# --- CONFIGURATION ---
MIN_DONORS = 15
VAR_QUANTILE = 0.25
GENE_SLOP = 500000
MIN_ABS_CORR = 0.1       # noise floor filter before FDR
N_THREADS = int(os.environ.get('SLURM_CPUS_PER_TASK', 8))
GENE_BATCH_SIZE = 500     # genes per thread batch

OUTPUT_DIR = "ALS02b_peakgene_byCT"

# --- PATHS ---
DONOR_META_PATH = '../../zhoujt/project/ALS/indiv_meta.txt'
CELL_META_PATH = '../../zhoujt/project/ALS/ALS_merged_ATAC_MSMOref_meta.csv.gz'
PEAK_HDF_PATH = '/large_storage/zhoulab/zhoujt/project/ALS/diff_peak/pseudobulk_peak.hdf'
RNA_HDF_PATH = '/large_storage/zhoulab/zhoujt/project/ALS/diff_gene/pseudobulk_gene.hdf'
TSS_BED_PATH = '/large_storage/zhoulab/ref/hg38/gencode/v30/gencode.v30.tss.bed'


def fast_spearman_with_pval(x, y):
    """
    Vectorized Spearman correlation with p-values via t-distribution.
    Input x: 1D array (gene expression, n_donors)
    Input y: 2D array (peaks x donors)
    Returns: (corr_array, pval_array) both shape (n_peaks,)
    """
    n = len(x)
    x_rank = rankdata(x)
    y_rank = np.apply_along_axis(rankdata, 1, y)

    x_dev = x_rank - np.mean(x_rank)
    y_dev = y_rank - np.mean(y_rank, axis=1, keepdims=True)

    cov = np.dot(y_dev, x_dev.T).flatten()
    x_var = np.sum(x_dev**2)
    y_var = np.sum(y_dev**2, axis=1)
    denominator = np.sqrt(x_var * y_var)

    with np.errstate(divide='ignore', invalid='ignore'):
        corr = cov / denominator
    corr = np.clip(corr, -1.0, 1.0)

    with np.errstate(divide='ignore', invalid='ignore'):
        r_sq = np.clip(corr ** 2, 0, 1.0 - 1e-15)
        t_stat = corr * np.sqrt((n - 2) / (1 - r_sq))

    pval = 2 * t_dist.sf(np.abs(t_stat), df=n - 2)
    pval[np.isnan(corr)] = np.nan
    return corr, pval


def process_gene_batch(gene_batch, rna_matrix_np, rna_gene_list, peak_matrix_np,
                       peak_id_list, peak_set, tss_ref, all_peaks_by_chrom,
                       ct, n_donors, gene_slop, min_abs_corr):
    """Process a batch of genes. Uses numpy arrays (no GIL contention)."""
    records = []
    rna_gene_idx = {g: i for i, g in enumerate(rna_gene_list)}
    peak_id_idx = {p: i for i, p in enumerate(peak_id_list)}

    for gene in gene_batch:
        if gene not in rna_gene_idx:
            continue
        if gene not in tss_ref.index:
            continue

        row = tss_ref.loc[gene]
        # Handle duplicate gene names in TSS ref (take first)
        if isinstance(row, pd.DataFrame):
            row = row.iloc[0]

        target_chrom = str(row['chrom'])
        if target_chrom not in all_peaks_by_chrom:
            continue

        chrom_peaks_ref = all_peaks_by_chrom[target_chrom]
        window_start = row['start'] - gene_slop
        window_end = row['end'] + gene_slop

        mask = (chrom_peaks_ref['start'].values >= window_start) & \
               (chrom_peaks_ref['end'].values <= window_end)
        valid_peak_ids = chrom_peaks_ref['peak_id'].values[mask]

        # Intersect with valid (high-variance) peaks
        available = [p for p in valid_peak_ids if p in peak_set]
        if not available:
            continue

        # Get numpy indices
        peak_indices = [peak_id_idx[p] for p in available]
        gene_idx = rna_gene_idx[gene]

        rho, pvals = fast_spearman_with_pval(
            rna_matrix_np[gene_idx],
            peak_matrix_np[peak_indices]
        )

        # Distances
        matched_mask = np.isin(chrom_peaks_ref['peak_id'].values, available)
        matched_starts = chrom_peaks_ref['start'].values[matched_mask]
        matched_ends = chrom_peaks_ref['end'].values[matched_mask]
        # Reorder to match 'available' order
        matched_df = chrom_peaks_ref[matched_mask].set_index('peak_id')
        peak_centers = np.array([(matched_df.loc[p, 'start'] + matched_df.loc[p, 'end']) / 2
                                  for p in available])
        distances = peak_centers - row['start']
        if row['strand'] == '-':
            distances = -distances

        for i, peak_id in enumerate(available):
            if np.isnan(rho[i]):
                continue
            if abs(rho[i]) < min_abs_corr:
                continue
            records.append({
                'cell_type': ct,
                'gene': gene,
                'peak_id': peak_id,
                'TSSdist': distances[i],
                'corr': rho[i],
                'pval': pvals[i],
                'n_donors': n_donors
            })

    return records


def optimize_memory(df):
    """Reduce memory by downcasting numeric types and categorizing strings."""
    for col in df.columns:
        col_type = df[col].dtype
        if col_type != object and col_type.name != 'category':
            c_min = df[col].min()
            c_max = df[col].max()
            if str(col_type)[:3] == 'int':
                if c_min > np.iinfo(np.int8).min and c_max < np.iinfo(np.int8).max:
                    df[col] = df[col].astype(np.int8)
                elif c_min > np.iinfo(np.int16).min and c_max < np.iinfo(np.int16).max:
                    df[col] = df[col].astype(np.int16)
                elif c_min > np.iinfo(np.int32).min and c_max < np.iinfo(np.int32).max:
                    df[col] = df[col].astype(np.int32)
            else:
                df[col] = df[col].astype(np.float32)
        elif col_type == object:
            num_unique = len(df[col].unique())
            if num_unique / len(df[col]) < 0.5:
                df[col] = df[col].astype('category')
    return df


def load_shared_data():
    """Load all shared reference data (called once per job)."""
    print("Loading shared data...")

    # Donor metadata
    donor_metadata = pd.read_csv(DONOR_META_PATH, sep='\t', index_col=0, header=0)
    donor_metadata.loc[donor_metadata['Type_ALS'].isna(), 'Type_ALS'] = \
        donor_metadata.loc[donor_metadata['Type_ALS'].isna(), 'Type']

    # Cell counts for sufficient donor filtering
    cell_metadata = pd.read_csv(CELL_META_PATH, index_col=0, header=0)
    cell_metadata['DonorID'] = cell_metadata.index.str.split('@').str[0]
    cell_counts = pd.crosstab(cell_metadata['DonorID'], cell_metadata['celltype_lr'])
    cell_counts['Vas'] = cell_counts['Endo'].fillna(0) + cell_counts['VLMC'].fillna(0)
    cell_counts = cell_counts.drop(columns=['Endo', 'VLMC'])
    del cell_metadata

    melted_counts = cell_counts.reset_index().melt(
        id_vars='DonorID', var_name='CellType', value_name='Count')
    melted_counts['CellType'] = (melted_counts['CellType']
        .str.replace(' ', '_', regex=False)
        .str.replace('/', '-', regex=False))
    sufficient_ncells = melted_counts[melted_counts['Count'] >= 15].copy()
    sufficient_ncells['index_key'] = (
        sufficient_ncells['DonorID'].astype(str) + '|' + sufficient_ncells['CellType'].astype(str))
    del cell_counts, melted_counts

    # Peak data
    print("  Loading peak pseudobulk...")
    peak_pseudobulk = pd.read_hdf(PEAK_HDF_PATH, key='data')
    peak_pseudobulk = np.log1p((peak_pseudobulk.div(peak_pseudobulk.sum(axis=1), axis=0) * 10000) + 1)
    peak_pseudobulk['DonorID'] = peak_pseudobulk.index.str.split('|').str[0]
    peak_pseudobulk['CellType'] = peak_pseudobulk.index.str.split('|').str[1]
    peak_pseudobulk = peak_pseudobulk[peak_pseudobulk.index.isin(sufficient_ncells['index_key'])]

    # RNA data
    print("  Loading RNA pseudobulk...")
    rna_data = pd.read_hdf(RNA_HDF_PATH, key='data')
    rna_data = np.log1p((rna_data.div(rna_data.sum(axis=1), axis=0) * 10000) + 1)
    rna_names = rna_data.columns
    rna_data['DonorID'] = rna_data.index.str.split('|').str[0]
    rna_data['CellType'] = rna_data.index.str.split('|').str[1]
    rna_data = rna_data[rna_data.index.isin(sufficient_ncells['index_key'])]

    print(f"  Peak shape: {peak_pseudobulk.shape}, RNA shape: {rna_data.shape}")

    # TSS reference
    tss_ref = pd.read_csv(TSS_BED_PATH, sep='\t', header=None,
                          names=['chrom', 'start', 'end', 'gene_id', 'gene_name', 'strand'])
    rna_tss_overlap = rna_names[rna_names.isin(tss_ref['gene_name'])]
    tss_ref = tss_ref.set_index('gene_name').loc[rna_tss_overlap]

    # Gene and peak column lists
    gene_cols = [g for g in rna_tss_overlap if g in rna_data.columns]
    peak_ids = [c for c in peak_pseudobulk.columns if c not in ['CellType', 'DonorID', 'index']]

    # Peak coordinates indexed by chromosome
    peak_coords_df = pd.DataFrame({'peak_id': peak_ids})
    split_coords = peak_coords_df['peak_id'].str.extract(r'(?P<chrom>[^:]+):(?P<start>\d+)-(?P<end>\d+)')
    peak_coords_df = pd.concat([peak_coords_df, split_coords], axis=1)
    peak_coords_df['start'] = peak_coords_df['start'].astype(int)
    peak_coords_df['end'] = peak_coords_df['end'].astype(int)
    all_peaks_by_chrom = {chrom: df.reset_index(drop=True) for chrom, df in peak_coords_df.groupby('chrom')}

    # Cell types
    cell_types = sorted(rna_data['CellType'].unique())

    print(f"  {len(cell_types)} cell types, {len(gene_cols)} genes, {len(peak_ids)} peaks")
    gc.collect()

    return {
        'peak_pseudobulk': peak_pseudobulk,
        'rna_data': rna_data,
        'tss_ref': tss_ref,
        'gene_cols': gene_cols,
        'peak_ids': peak_ids,
        'all_peaks_by_chrom': all_peaks_by_chrom,
        'cell_types': cell_types,
    }


def process_cell_type(ct, data):
    """Process a single cell type: variance filter, correlate, FDR correct, save."""
    ct_safe = str(ct).replace(' ', '_').replace('/', '-')
    out_path = os.path.join(OUTPUT_DIR, f"ALS02b_peakgene_{ct_safe}.pkl")

    if os.path.exists(out_path):
        print(f"Skipping {ct}: output already exists at {out_path}")
        return

    print(f"\n{'='*40}\nProcessing Cell Type: {ct}\n{'='*40}")

    rna_data = data['rna_data']
    peak_pseudobulk = data['peak_pseudobulk']
    gene_cols = data['gene_cols']
    peak_ids = data['peak_ids']
    tss_ref = data['tss_ref']
    all_peaks_by_chrom = data['all_peaks_by_chrom']

    # --- 1. VARIANCE FILTERING ---
    rna_rows = rna_data['CellType'] == ct
    peak_rows = peak_pseudobulk['CellType'] == ct

    ct_rna_data = rna_data.loc[rna_rows, gene_cols]
    rna_var = ct_rna_data.var()
    valid_genes = rna_var[rna_var > rna_var.quantile(VAR_QUANTILE)].index.tolist()

    if not valid_genes:
        print(f"Skipping {ct}: No variable genes.")
        return

    ct_peak_data = peak_pseudobulk.loc[peak_rows, peak_ids]
    peak_var = ct_peak_data.var()
    valid_peaks = peak_var[peak_var > peak_var.quantile(VAR_QUANTILE)].index.tolist()

    if not valid_peaks:
        print(f"Skipping {ct}: No variable peaks.")
        return

    # --- 2. DATA PREPARATION ---
    rna_subset = ct_rna_data[valid_genes]
    rna_subset.index = rna_data.loc[rna_rows, 'DonorID'].values
    rna_subset = rna_subset.T

    peak_subset = ct_peak_data[valid_peaks]
    peak_subset.index = peak_pseudobulk.loc[peak_rows, 'DonorID'].values
    peak_subset = peak_subset.T

    common_donors = rna_subset.columns.intersection(peak_subset.columns).sort_values()
    n_donors = len(common_donors)

    if n_donors < MIN_DONORS:
        print(f"Skipping {ct}: Not enough common donors ({n_donors})")
        return

    rna_matrix = rna_subset[common_donors]
    peak_matrix = peak_subset[common_donors]

    # Convert to numpy for thread-safe access (no pandas overhead)
    rna_matrix_np = rna_matrix.values
    rna_gene_list = list(rna_matrix.index)
    peak_matrix_np = peak_matrix.values
    peak_id_list = list(peak_matrix.index)
    peak_set = set(peak_id_list)

    del rna_subset, peak_subset, ct_rna_data, ct_peak_data
    gc.collect()

    # --- 3. PARALLEL GENE PROCESSING ---
    # Split genes into batches for thread pool
    genes_to_process = [g for g in valid_genes if g in tss_ref.index and g in set(rna_gene_list)]
    n_batches = max(1, len(genes_to_process) // GENE_BATCH_SIZE)
    gene_batches = [genes_to_process[i::n_batches] for i in range(n_batches)]

    print(f"  {len(genes_to_process)} genes in {n_batches} batches, {N_THREADS} threads, {n_donors} donors")

    all_records = []

    with ThreadPoolExecutor(max_workers=N_THREADS) as executor:
        futures = []
        for batch in gene_batches:
            fut = executor.submit(
                process_gene_batch,
                batch, rna_matrix_np, rna_gene_list, peak_matrix_np,
                peak_id_list, peak_set, tss_ref, all_peaks_by_chrom,
                ct, n_donors, GENE_SLOP, MIN_ABS_CORR
            )
            futures.append(fut)

        for i, fut in enumerate(futures):
            records = fut.result()
            all_records.extend(records)
            if (i + 1) % 10 == 0:
                print(f"  Completed batch {i+1}/{len(futures)} ({len(all_records)} records so far)")

    del rna_matrix_np, peak_matrix_np
    gc.collect()

    # --- 4. FDR CORRECTION ---
    qc = {
        'CellType': ct,
        'n_donors': n_donors,
        'n_genes_varfiltered': len(valid_genes),
        'n_peaks_varfiltered': len(valid_peaks),
    }

    if all_records:
        ct_df = pd.DataFrame(all_records)
        pvals_array = ct_df['pval'].values
        valid_mask = ~np.isnan(pvals_array)
        fdr_values = np.full_like(pvals_array, np.nan)

        if valid_mask.sum() > 0:
            _, fdr_values[valid_mask], _, _ = multipletests(
                pvals_array[valid_mask], alpha=0.05, method='fdr_bh')

        ct_df['fdr'] = fdr_values
        n_before_fdr = len(ct_df)
        ct_df = ct_df[ct_df['fdr'] < 0.1].copy()
        n_after_fdr = len(ct_df)

        print(f"  {ct}: {n_before_fdr} pairs -> {n_after_fdr} after FDR<0.1 "
              f"({100*n_after_fdr/max(n_before_fdr,1):.1f}%)")

        qc.update({
            'pairs_after_corr_filter': n_before_fdr,
            'pairs_after_fdr': n_after_fdr,
            'fdr_retention_pct': round(100 * n_after_fdr / max(n_before_fdr, 1), 2),
            'median_pval': float(np.nanmedian(ct_df['pval'].values)) if n_after_fdr > 0 else np.nan,
            'median_fdr': float(np.nanmedian(ct_df['fdr'].values)) if n_after_fdr > 0 else np.nan,
            'median_abs_corr': float(np.nanmedian(np.abs(ct_df['corr'].values))) if n_after_fdr > 0 else np.nan,
        })

        # Memory-optimize and save
        ct_df = optimize_memory(ct_df)
        ct_df.to_pickle(out_path)
        print(f"  Saved {len(ct_df)} records to {out_path}")
    else:
        print(f"  {ct}: 0 pairs (no records)")
        qc.update({
            'pairs_after_corr_filter': 0, 'pairs_after_fdr': 0,
            'fdr_retention_pct': 0, 'median_pval': np.nan,
            'median_fdr': np.nan, 'median_abs_corr': np.nan,
        })

    # Save QC for this cell type
    qc_path = os.path.join(OUTPUT_DIR, f"ALS02b_qc_{ct_safe}.csv")
    pd.DataFrame([qc]).to_csv(qc_path, index=False)
    gc.collect()


def merge_results():
    """Merge per-CT outputs into a single file."""
    print("Merging per-cell-type results...")
    os.makedirs(OUTPUT_DIR, exist_ok=True)

    # Merge peak-gene correlations
    pkl_files = sorted([f for f in os.listdir(OUTPUT_DIR) if f.startswith("ALS02b_peakgene_") and f.endswith(".pkl")])
    if not pkl_files:
        print("No per-CT pickle files found to merge.")
        return

    dfs = []
    for f in pkl_files:
        path = os.path.join(OUTPUT_DIR, f)
        df = pd.read_pickle(path)
        dfs.append(df)
        print(f"  {f}: {len(df)} records")

    merged = pd.concat(dfs, ignore_index=True)
    merged = merged.sort_values(by='corr', ascending=False)

    out_path = "ALS02b_Peak_Gene_correlations_500kb_allcorr_statfiltered.pkl"
    merged.to_pickle(out_path)
    print(f"\nMerged {len(merged)} total records -> {out_path}")

    # Merge QC
    qc_files = sorted([f for f in os.listdir(OUTPUT_DIR) if f.startswith("ALS02b_qc_") and f.endswith(".csv")])
    if qc_files:
        qc_dfs = [pd.read_csv(os.path.join(OUTPUT_DIR, f)) for f in qc_files]
        qc_merged = pd.concat(qc_dfs, ignore_index=True)
        qc_merged.to_csv("ALS02b_statfilter_qc_metrics.csv", index=False)
        print(f"QC metrics saved ({len(qc_merged)} cell types):")
        print(qc_merged.to_string(index=False))


def main():
    # Determine mode: merge vs single cell type
    if len(sys.argv) > 1 and sys.argv[1] == 'merge':
        merge_results()
        return

    # Get task ID from SLURM or command line
    if len(sys.argv) > 1:
        task_id = int(sys.argv[1])
    else:
        task_id = int(os.environ.get('SLURM_ARRAY_TASK_ID', 0))

    # Load shared data
    data = load_shared_data()
    cell_types = data['cell_types']

    if task_id >= len(cell_types):
        print(f"Task ID {task_id} >= {len(cell_types)} cell types. Nothing to do.")
        return

    os.makedirs(OUTPUT_DIR, exist_ok=True)

    ct = cell_types[task_id]
    print(f"SLURM task {task_id}: cell type = {ct}")

    process_cell_type(ct, data)
    print("Done.")


if __name__ == '__main__':
    main()
