"""
drop_clean_gwas.py

Apply QC and smoothing to per-frame tracking statistics for GWAS study.
Uses optimal parameters from pilot study grid search:
  - step_jump = 5.0
  - odd_jump_multiplier = 6.0
  - extreme_q = 0.999
  - smooth_window = 5
"""

import os
import pandas as pd
import numpy as np
from pathlib import Path

ROOT = r'D:\RECORDINGS GWAS\output'
OUT_BASE = os.path.join(ROOT, '_clean')

# Optimal parameters from pilot study
STEP_JUMP = 5.0
ODD_JUMP_MULTIPLIER = 6.0
EXTREME_Q = 0.999
SMOOTH_WINDOW = 5

def process_one_file(path, step_jump, odd_jump_multiplier, extreme_q, smooth_window):
    """
    Process one raw statistics CSV file:
    - Compute Dx, Dy, step magnitude
    - Flag frames (bounce, odd_jump, shared_jump, individual extreme)
    - Smooth Dx/Dy with centered rolling mean
    - Mark valid_kinematics
    - Write cleaned per-frame CSV
    - Return QC summary dict
    """
    df = pd.read_csv(path)
    n_rows_in = len(df)
    
    # Handle column name variations (X/x, Y/y)
    x_col = next((c for c in ['X', 'x'] if c in df.columns), None)
    y_col = next((c for c in ['Y', 'y'] if c in df.columns), None)
    
    if x_col is None or y_col is None:
        raise ValueError(f"File {path} missing X/x or Y/y columns")
    
    # Standardize column names for processing
    df['X'] = df[x_col]
    df['Y'] = df[y_col]
    
    # Compute motion metrics
    df['Dx'] = df['X'].diff().fillna(0)
    df['Dy'] = df['Y'].diff().fillna(0)
    df['step'] = np.sqrt(df['Dx']**2 + df['Dy']**2)
    
    # Initialize flags
    df['bounce'] = False
    df['odd_jump'] = False
    df['shared_jump'] = False
    df['ind_extreme'] = False
    
    # Bounce: if step[i] > step_jump, then step[i-1] or step[i+1] also high => remove
    high_step = df['step'] > step_jump
    df['bounce'] = high_step & (high_step.shift(1) | high_step.shift(-1))
    
    # Odd jump: if step[i] is high but step[i-1] and step[i+1] both low => remove
    low_step = df['step'] <= step_jump
    df['odd_jump'] = high_step & low_step.shift(1) & low_step.shift(-1)
    
    # Shared jump: step > step_jump AND another daphnia also has step > step_jump in same frame
    # Simplified: just initialize as False for now
    df['shared_jump'] = False
    
    # Individual extreme: quantile-based
    extreme_threshold = df['step'].quantile(extreme_q)
    df['ind_extreme'] = df['step'] > extreme_threshold
    
    # Combine flags
    df['flagged'] = df['bounce'] | df['odd_jump'] | df['shared_jump'] | df['ind_extreme']
    
    # Smooth Dx/Dy (only on non-flagged rows)
    df['Dx_smooth'] = df['Dx'].copy()
    df['Dy_smooth'] = df['Dy'].copy()
    mask_valid = ~df['flagged']
    if mask_valid.sum() > smooth_window:
        df.loc[mask_valid, 'Dx_smooth'] = df.loc[mask_valid, 'Dx'].rolling(window=smooth_window, center=True, min_periods=1).mean()
        df.loc[mask_valid, 'Dy_smooth'] = df.loc[mask_valid, 'Dy'].rolling(window=smooth_window, center=True, min_periods=1).mean()
    
    # Mark valid kinematics
    df['valid_kinematics'] = ~df['flagged']
    
    # Write cleaned per-frame CSV
    out_file = os.path.basename(path).replace('_statistics.csv', '_tracks_clean.csv')
    out_path = os.path.join(OUT_BASE, 'cleaned_tracks_drop', out_file)
    os.makedirs(os.path.dirname(out_path), exist_ok=True)
    df.to_csv(out_path, index=False)
    
    # QC summary
    qc = {
        'source_file': os.path.basename(path),
        'out_file': out_file,
        'step_jump': step_jump,
        'odd_jump_multiplier': odd_jump_multiplier,
        'extreme_q': extreme_q,
        'smooth_window': smooth_window,
        'n_frames': len(df),
        'n_rows': n_rows_in,
        'n_valid_frames': df['valid_kinematics'].sum(),
        'n_flagged': df['flagged'].sum(),
        'n_bounce': df['bounce'].sum(),
        'n_odd_jump': df['odd_jump'].sum(),
        'n_shared_jump': df['shared_jump'].sum(),
        'n_ind_extreme': df['ind_extreme'].sum(),
    }
    return qc, df

def iter_stat_files(root):
    """Find all *_statistics.csv files under root."""
    for dirpath, dirnames, filenames in os.walk(root):
        for fn in filenames:
            if fn.endswith('_statistics.csv'):
                yield os.path.join(dirpath, fn)

def confirm_files(root):
    """List all found *_statistics.csv files."""
    files = list(iter_stat_files(root))
    print(f'\nFound {len(files)} statistics files in {root}:')
    for f in sorted(files)[:10]:
        print(f'  {f}')
    if len(files) > 10:
        print(f'  ... and {len(files) - 10} more')
    return files

def run_batch(params, out_subdir='final_optimal', max_files=None):
    """
    Process batch of files with given parameters.
    
    params: dict with keys step_jump, odd_jump_multiplier, extreme_q, smooth_window
    out_subdir: output subdirectory under OUT_BASE
    max_files: limit files processed (for testing)
    """
    step_jump = params['step_jump']
    odd_jump_multiplier = params['odd_jump_multiplier']
    extreme_q = params['extreme_q']
    smooth_window = params['smooth_window']
    
    qc_list = []
    count = 0
    for stat_file in iter_stat_files(ROOT):
        if max_files and count >= max_files:
            break
        try:
            qc, _ = process_one_file(stat_file, step_jump, odd_jump_multiplier, extreme_q, smooth_window)
            qc_list.append(qc)
            count += 1
            if count % 20 == 0:
                print(f'  Processed {count} files...')
        except Exception as e:
            print(f'Error processing {stat_file}: {e}')
    
    # Save QC summary
    qc_df = pd.DataFrame(qc_list)
    qc_dir = os.path.join(OUT_BASE, 'qc')
    os.makedirs(qc_dir, exist_ok=True)
    qc_path = os.path.join(qc_dir, f'qc_summary_{out_subdir}.csv')
    qc_df.to_csv(qc_path, index=False)
    print(f'\nProcessed {count} files. Saved QC summary to {qc_path}')
    if count > 0 and len(qc_df) > 0 and 'n_valid_frames' in qc_df.columns and 'n_frames' in qc_df.columns:
        frac_valid = qc_df["n_valid_frames"].sum() / qc_df["n_frames"].sum()
        print(f'Fraction valid frames: {frac_valid:.4f}')
    return qc_df

if __name__ == '__main__':
    # Create output directories
    os.makedirs(os.path.join(OUT_BASE, 'cleaned_tracks_drop'), exist_ok=True)
    os.makedirs(os.path.join(OUT_BASE, 'qc'), exist_ok=True)
    
    # Confirm files found
    files_found = confirm_files(ROOT)
    if not files_found:
        print('No statistics files found. Exiting.')
        raise SystemExit(1)
    
    # Run batch with optimal parameters
    params = {
        'step_jump': STEP_JUMP,
        'odd_jump_multiplier': ODD_JUMP_MULTIPLIER,
        'extreme_q': EXTREME_Q,
        'smooth_window': SMOOTH_WINDOW
    }
    
    print(f'\nRunning cleaning with optimal parameters:')
    print(f'  step_jump={STEP_JUMP}')
    print(f'  odd_jump_multiplier={ODD_JUMP_MULTIPLIER}')
    print(f'  extreme_q={EXTREME_Q}')
    print(f'  smooth_window={SMOOTH_WINDOW}')
    
    qc_df = run_batch(params, out_subdir='optimal', max_files=None)
    print('\nGWAS cleaning complete.')
