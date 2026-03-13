"""
Comprehensive Unified Analysis Module for Cardiac Fibrosis.

Reads consolidated CSVs containing topological (BFS) and functional (CA) data.
Generates publication-quality plots (Sigmoid fits, Tortuosity, Vulnerability, Kinematics)
without markers, aligned with percolation thresholds. Also builds extensive distributions
and a robust statistical TXT report.
"""

import argparse
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
from scipy.optimize import curve_fit
from scipy import stats
from pathlib import Path
import warnings

warnings.filterwarnings('ignore') # Suppress seaborn/nan warnings for clean output

# --- GLOBAL PLOT SETTINGS ---
sns.set_theme(style="whitegrid", context="paper", font_scale=1.2)

FIBROSIS_ORDER = ['Stochastic', 'Compact', 'Diffuse', 'Interstitial', 'Patchy']
TYPE_COLORS = {
    'Stochastic': '#444444',
    'Compact': '#0000A2',
    'Diffuse': '#50AD9F',
    'Interstitial': '#E9C716',
    'Patchy': '#BC272D'
}

METRIC_COLUMNS = [
    'bfs_len_horiz_min_rel', 'bfs_len_horiz_avg_rel',
    'bfs_len_vert_min_rel', 'bfs_len_vert_avg_rel',
    'max_expansion_ratio', 'vulnerable_zones_count', 'udb_events_count',
    'cv_unblocked_fastest', 'cv_unblocked_mean', 
    'cv_blocked_fastest', 'cv_blocked_mean'
]

# --- MATHEMATICAL MODEL (SIGMOID) ---
def sigmoid(x, k, x0):
    return 1.0 / (1.0 + np.exp(np.clip(k * (x - x0), -500, 500)))

def fit_sigmoid(x_data, y_data):
    p0 = [20.0, 0.5]
    bounds = ([0.0, 0.0], [500.0, 1.0])
    try:
        popt, _ = curve_fit(sigmoid, x_data, y_data, p0=p0, bounds=bounds, maxfev=10000)
        k_opt, pc_opt = popt
        return k_opt, pc_opt
    except RuntimeError:
        return None, None

# --- DATA PROCESSING ---
def load_and_clean_data(input_dir):
    input_path = Path(input_dir)
    csv_files = list(input_path.glob("unified_results_*.csv"))
    
    if not csv_files:
        raise FileNotFoundError(f"No CSV files found in {input_dir}")
        
    dfs = [pd.read_csv(f) for f in csv_files]
    full_df = pd.concat(dfs, ignore_index=True)
    full_df['fibrosis_type'] = full_df['fibrosis_type'].str.capitalize()
    full_df = full_df[full_df['fibrosis_type'].isin(FIBROSIS_ORDER)]
    
    # Clean -1.0 to NaN for proper statistical/mean tracking (excluding booleans)
    for col in METRIC_COLUMNS:
        if col in full_df.columns:
            full_df[col] = full_df[col].replace(-1.0, np.nan)
            
    full_df['percolation_prob_horiz'] = full_df['percolates_horiz'].astype(int)
    return full_df

# --- PLOTTING MODULES ---

def plot_percolation_and_get_thresholds(df, out_dir):
    """Fits sigmoids, plots percolation data, and extracts pc for reference lines."""
    sub_dir = out_dir / "percolation"
    sub_dir.mkdir(parents=True, exist_ok=True)
    
    thresholds = {} # Dictionary to store global pc per fibrosis type
    summary_data = []

    for ftype in FIBROSIS_ORDER:
        df_type = df[df['fibrosis_type'] == ftype]
        if df_type.empty:
            continue
            
        color = TYPE_COLORS[ftype]
        
        # Global Fit
        glob_stats = df_type.groupby('density')['percolation_prob_horiz'].mean().reset_index()
        x_g, y_g = glob_stats['density'].values, glob_stats['percolation_prob_horiz'].values
        k_g, pc_g = fit_sigmoid(x_g, y_g)
        
        if pc_g is not None:
            thresholds[ftype] = pc_g
            
            # Global Plot
            fig, ax = plt.subplots(figsize=(8, 6), dpi=300)
            ax.scatter(x_g, y_g, color='black', alpha=0.4, label='Data Mean')
            x_fit = np.linspace(0, 1, 300)
            ax.plot(x_fit, sigmoid(x_fit, k_g, pc_g), color=color, linewidth=2.5, label=f'Fit ($p_c={pc_g:.3f}$)')
            ax.axvline(x=pc_g, color='black', linestyle='--', alpha=0.6)
            ax.set_title(f'Global Percolation Threshold: {ftype}', fontweight='bold')
            ax.set_xlabel('Fibrosis Density')
            ax.set_ylabel('Percolation Probability')
            ax.legend()
            fig.savefig(sub_dir / f"sigmoid_global_{ftype.lower()}.png", bbox_inches='tight')
            plt.close(fig)

        # Stratified Fit
        angles = sorted(df_type['fiber_angle_deg'].unique())
        if len(angles) > 1:
            fig, ax = plt.subplots(figsize=(8, 6), dpi=300)
            ang_palette = sns.color_palette("bright", len(angles))
            angle_dict = {}
            for ang, c in zip(angles, ang_palette):
                ang_stats = df_type[df_type['fiber_angle_deg'] == ang].groupby('density')['percolation_prob_horiz'].mean().reset_index()
                k_a, pc_a = fit_sigmoid(ang_stats['density'].values, ang_stats['percolation_prob_horiz'].values)
                if pc_a is not None:
                    ax.plot(x_fit, sigmoid(x_fit, k_a, pc_a), color=c, linewidth=2, label=f"{int(ang)}° ($p_c={pc_a:.3f}$)")
                    angle_dict[ang] = pc_a
            
            ax.set_title(f'Stratified Thresholds: {ftype}', fontweight='bold')
            ax.set_xlabel('Fibrosis Density')
            ax.set_ylabel('Percolation Probability')
            ax.legend(title='Fiber Angle')
            fig.savefig(sub_dir / f"sigmoid_stratified_{ftype.lower()}.png", bbox_inches='tight')
            plt.close(fig)
            
            summary_data.append({'type': ftype, 'angle_pc': angle_dict})
        elif pc_g is not None:
            summary_data.append({'type': ftype, 'angle_pc': {angles[0]: pc_g}})

    # Summary Plot (pc vs Angle)
    if summary_data:
        fig, ax = plt.subplots(figsize=(8, 6), dpi=300)
        all_angles = sorted(list(set(ang for d in summary_data for ang in d['angle_pc'].keys())))
        
        for data in summary_data:
            ftype = data['type']
            color = TYPE_COLORS[ftype]
            if ftype == 'Stochastic':
                pc_val = list(data['angle_pc'].values())[0]
                ax.axhline(y=pc_val, color=color, linestyle='--', linewidth=2.5, label=f"{ftype} ($p_c={pc_val:.3f}$)")
            else:
                angs = list(data['angle_pc'].keys())
                pcs = list(data['angle_pc'].values())
                ax.plot(angs, pcs, marker='o', color=color, linewidth=2.5, label=ftype)
                
        ax.set_title('Percolation Threshold ($p_c$) vs. Fiber Angle', fontweight='bold')
        ax.set_xlabel('Fiber Angle (Degrees)')
        ax.set_ylabel('Percolation Threshold ($p_c$)')
        if len(all_angles) > 1:
            ax.set_xticks(all_angles)
        ax.legend(title='Fibrosis Type')
        fig.savefig(sub_dir / "summary_pc_vs_angle.png", bbox_inches='tight')
        plt.close(fig)
        
    return thresholds

def plot_metric_vs_density(df, metric, title, ylabel, out_path, thresholds):
    """Generic plotter for metric vs density with pc reference lines. No markers."""
    if metric not in df.columns or df[metric].dropna().empty:
        return
        
    fig, ax = plt.subplots(figsize=(8, 6), dpi=300)
    sns.lineplot(data=df, x='density', y=metric, hue='fibrosis_type',
                 palette=TYPE_COLORS, hue_order=[t for t in FIBROSIS_ORDER if t in df['fibrosis_type'].unique()],
                 markers=False, dashes=False, errorbar=('ci', 95), linewidth=2.5, ax=ax)
    
    # Draw vertical pc thresholds
    for ftype, pc in thresholds.items():
        if ftype in df['fibrosis_type'].unique():
            ax.axvline(x=pc, color=TYPE_COLORS[ftype], linestyle=':', alpha=0.6)
            
    ax.set_title(title, fontweight='bold')
    ax.set_xlabel('Fibrosis Density')
    ax.set_ylabel(ylabel)
    ax.legend(title='Fibrosis Type')
    fig.savefig(out_path, bbox_inches='tight')
    plt.close(fig)

def generate_line_plots(df, out_dir, thresholds):
    """Generates all line plots categorized by analysis type."""
    
    # 1. Tortuosity
    p_dir = out_dir / "tortuosity"
    p_dir.mkdir(parents=True, exist_ok=True)
    plot_metric_vs_density(df, 'bfs_len_horiz_avg_rel', 'Horizontal Tortuosity (Average Path)', 'Relative Path Length', p_dir / "horizontal_tortuosity_avg.png", thresholds)
    plot_metric_vs_density(df, 'bfs_len_vert_avg_rel', 'Vertical Tortuosity (Average Path)', 'Relative Path Length', p_dir / "vertical_tortuosity_avg.png", thresholds)
    plot_metric_vs_density(df, 'bfs_len_horiz_min_rel', 'Horizontal Tortuosity (Shortest Path)', 'Relative Path Length', p_dir / "horizontal_tortuosity_min.png", thresholds)
    plot_metric_vs_density(df, 'bfs_len_vert_min_rel', 'Vertical Tortuosity (Shortest Path)', 'Relative Path Length', p_dir / "vertical_tortuosity_min.png", thresholds)
    
    # 2. Vulnerability
    v_dir = out_dir / "vulnerability"
    v_dir.mkdir(parents=True, exist_ok=True)
    plot_metric_vs_density(df, 'max_expansion_ratio', 'Maximum Expansion Ratio (Mismatch)', 'Max $N_{sink}/N_{source}$', v_dir / "max_mismatch.png", thresholds)
    plot_metric_vs_density(df, 'vulnerable_zones_count', 'Vulnerable Isthmuses', 'Cell Count Exceeding Threshold', v_dir / "vulnerable_zones.png", thresholds)
    plot_metric_vs_density(df, 'udb_events_count', 'Unidirectional Blocks (Functional Collisions)', 'UDB Events Count', v_dir / "udb_events.png", thresholds)
    
    # 3. Kinematics
    k_dir = out_dir / "kinematics"
    k_dir.mkdir(parents=True, exist_ok=True)
    plot_metric_vs_density(df, 'cv_unblocked_fastest', 'Conduction Velocity: Structural Fastest Route', 'CV (Unblocked Fastest)', k_dir / "cv_unblocked_fastest.png", thresholds)
    plot_metric_vs_density(df, 'cv_unblocked_mean', 'Conduction Velocity: Structural Mean Route', 'CV (Unblocked Mean)', k_dir / "cv_unblocked_mean.png", thresholds)
    plot_metric_vs_density(df, 'cv_blocked_fastest', 'Conduction Velocity: Functional Fastest Route (With Delays)', 'CV (Blocked Fastest)', k_dir / "cv_blocked_fastest.png", thresholds)
    plot_metric_vs_density(df, 'cv_blocked_mean', 'Conduction Velocity: Functional Mean Route (With Delays)', 'CV (Blocked Mean)', k_dir / "cv_blocked_mean.png", thresholds)

def generate_distribution_plots(df, out_dir):
    """Generates Overall Histograms, 5-panel Histograms, and Boxplots for every metric."""
    d_dir = out_dir / "distributions"
    h_overall = d_dir / "histograms_overall"
    h_5panel = d_dir / "histograms_5panel"
    b_plot = d_dir / "boxplots"
    for d in [h_overall, h_5panel, b_plot]: d.mkdir(parents=True, exist_ok=True)

    available_types = [t for t in FIBROSIS_ORDER if t in df['fibrosis_type'].unique()]

    for metric in METRIC_COLUMNS:
        if metric not in df.columns or df[metric].dropna().empty: continue
        clean_df = df.dropna(subset=[metric])

        # 1. Overall Histogram
        fig, ax = plt.subplots(figsize=(8, 6), dpi=300)
        sns.histplot(data=clean_df, x=metric, hue='fibrosis_type', palette=TYPE_COLORS, 
                     hue_order=available_types, element="step", alpha=0.3, ax=ax)
        ax.set_title(f"Overall Distribution: {metric}", fontweight='bold')
        fig.savefig(h_overall / f"hist_overall_{metric}.png", bbox_inches='tight')
        plt.close(fig)

        # 2. 5-Panel Histogram (Shared Y)
        fig, axes = plt.subplots(1, len(available_types), figsize=(4 * len(available_types), 5), sharey=True, dpi=300)
        if len(available_types) == 1: axes = [axes] # Handle single type case
        fig.suptitle(f"Distribution Breakdown: {metric}", fontweight='bold', y=1.05)
        
        for ax, ftype in zip(axes, available_types):
            type_df = clean_df[clean_df['fibrosis_type'] == ftype]
            sns.histplot(data=type_df, x=metric, color=TYPE_COLORS[ftype], bins=20, ax=ax)
            ax.set_title(f"{ftype}\n(N={len(type_df)})")
            ax.set_xlabel(metric)
        plt.tight_layout()
        fig.savefig(h_5panel / f"hist_5panel_{metric}.png", bbox_inches='tight')
        plt.close(fig)

        # 3. Boxplot
        fig, ax = plt.subplots(figsize=(8, 6), dpi=300)
        sns.boxplot(data=clean_df, x='fibrosis_type', y=metric, palette=TYPE_COLORS, order=available_types, ax=ax)
        ax.set_title(f"Variance & Outliers: {metric}", fontweight='bold')
        ax.set_xlabel('Fibrosis Type')
        fig.savefig(b_plot / f"boxplot_{metric}.png", bbox_inches='tight')
        plt.close(fig)

# --- REPORT GENERATION ---
def build_txt_report(df, thresholds, out_dir):
    report = []
    report.append("=========================================================")
    report.append("  UNIFIED CARDIAC FIBROSIS STATISTICAL REPORT")
    report.append("=========================================================\n")
    
    # 1. Executive Summary (Thresholds)
    report.append("1. PERCOLATION THRESHOLDS (pc)")
    report.append("-" * 40)
    for ftype in FIBROSIS_ORDER:
        if ftype in thresholds:
            report.append(f"   {ftype.ljust(15)} : {thresholds[ftype]:.4f}")
    report.append("\n")

    # 2. Descriptive Statistics Table
    report.append("2. DESCRIPTIVE STATISTICS (Excluding Blocked/NaN states)")
    report.append("-" * 40)
    for ftype in [t for t in FIBROSIS_ORDER if t in df['fibrosis_type'].unique()]:
        report.append(f"\n>> {ftype.upper()} FIBROSIS")
        df_t = df[df['fibrosis_type'] == ftype]
        stats_df = df_t[METRIC_COLUMNS].describe().T
        # Formatting the describe output to string
        report.append(stats_df[['count', 'mean', 'std', 'min', '50%', 'max']].to_string(float_format=lambda x: f"{x:.3f}"))
    report.append("\n")

    # 3. Statistical Tests (Kruskal-Wallis)
    report.append("3. STATISTICAL SIGNIFICANCE (Kruskal-Wallis H-test across Fibrosis Types)")
    report.append("-" * 40)
    report.append("Null hypothesis: Medians of all fibrosis groups are equal.")
    report.append("Significance level alpha = 0.05.\n")
    
    for metric in METRIC_COLUMNS:
        if metric not in df.columns: continue
        
        groups = [df[df['fibrosis_type'] == ftype][metric].dropna().values 
                  for ftype in FIBROSIS_ORDER if ftype in df['fibrosis_type'].unique()]
        
        # Only run test if we have at least 2 valid groups with data
        valid_groups = [g for g in groups if len(g) > 0]
        if len(valid_groups) > 1:
            stat, p_val = stats.kruskal(*valid_groups)
            sig = "***" if p_val < 0.001 else "**" if p_val < 0.01 else "*" if p_val < 0.05 else "ns"
            report.append(f"{metric.ljust(25)} | H-stat: {stat:>8.2f} | p-value: {p_val:>8.2e} [{sig}]")

    report_path = out_dir / "comprehensive_statistical_report.txt"
    with open(report_path, "w") as f:
        f.write("\n".join(report))
    return report_path

# --- MAIN EXECUTOR ---
def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--input_dir", type=str, required=True, help="Directory containing unified CSVs.")
    parser.add_argument("--output_dir", type=str, default=None, help="Output directory.")
    args = parser.parse_args()
    
    in_path = Path(args.input_dir)
    out_path = Path(args.output_dir) if args.output_dir else in_path.parent / "comprehensive_analysis"
    
    print("Loading and cleaning data...")
    df = load_and_clean_data(in_path)
    
    print("Fitting Sigmoids and extracting Thresholds...")
    thresholds = plot_percolation_and_get_thresholds(df, out_path)
    
    print("Generating Continuous Line Plots (Tortuosity, Vulnerability, Kinematics)...")
    generate_line_plots(df, out_path, thresholds)
    
    print("Generating Distributions (Histograms and Boxplots)...")
    generate_distribution_plots(df, out_path)
    
    print("Running Statistical Tests and drafting TXT Report...")
    report_file = build_txt_report(df, thresholds, out_path)
    
    print(f"\nSUCCESS! All analyses saved to: {out_path}")
    print(f"Read the full statistics at: {report_file.name}")

if __name__ == "__main__":
    main()