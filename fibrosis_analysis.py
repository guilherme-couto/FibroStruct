"""
Unified Structural and Functional Analysis Framework for Cardiac Fibrosis.

This script orchestrates the generation of GNT fibrosis meshes and executes
a suite of topological and Cellular Automata (CA) analyses to evaluate
arrhythmia vulnerability.

Capabilities:
1. Horizontal and Vertical Structural Percolation (BFS shortest paths).
2. Source-Sink Mismatch Evaluation (Kernel-based expansion ratios).
3. Functional Unidirectional Block (UDB) detection.
4. Conduction Velocity (CV) tracking (baseline, unblocked, and blocked).
"""

import os, subprocess, logging, argparse, sys
import numpy as np
import pandas as pd
from datetime import datetime
from pathlib import Path
from collections import deque
from scipy.ndimage import label, maximum_filter, convolve, generate_binary_structure
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch
from concurrent.futures import ProcessPoolExecutor, as_completed

# --- PATH CONFIGURATION ---
CWD = Path.cwd()
OCTAVE_SCRIPT_DIR = CWD / "perlin-fibrosis-generator"

# --- HELPER FUNCTIONS ---
def setup_logging(log_file=None):
    root_logger = logging.getLogger()
    root_logger.setLevel(logging.INFO)
    if root_logger.hasHandlers():
        root_logger.handlers.clear()

    console_fmt = logging.Formatter('%(asctime)s | %(levelname)-7s | %(message)s', datefmt='%H:%M:%S')
    console_handler = logging.StreamHandler(sys.stdout)
    console_handler.setFormatter(console_fmt)
    root_logger.addHandler(console_handler)

    if log_file:
        log_path = Path(log_file)
        log_path.parent.mkdir(parents=True, exist_ok=True)
        file_fmt = logging.Formatter('%(asctime)s - %(levelname)s - %(message)s', datefmt='%Y-%m-%d %H:%M:%S')
        file_handler = logging.FileHandler(log_path, mode='w')
        file_handler.setFormatter(file_fmt)
        root_logger.addHandler(file_handler)

# --- MESH GENERATION & PARSING ---
def generate_fibrosis_mesh(mesh_config, output_batch_dir):
    f_type = mesh_config["fibrosis_type"]
    angle_deg = mesh_config["angle_deg"]
    density = mesh_config["density"]
    seed = mesh_config["seed"]
    dim_mode = mesh_config["dim_mode"]
    domain_vec = mesh_config["domain_dims"]
    shape = mesh_config["shape"]
    core_vec = mesh_config["core_dims"]

    output_dir = Path(output_batch_dir) / f_type
    output_dir.mkdir(parents=True, exist_ok=True)
    
    filename_no_ext = f"{f_type}_angle{angle_deg}_density{density:.2f}_seed{seed}"
    full_output_path = output_dir / filename_no_ext
    final_mesh_path = output_dir / f"{filename_no_ext}.alg"

    if final_mesh_path.exists():
        return str(final_mesh_path)

    domain_str = ','.join(map(str, domain_vec))
    core_str = ','.join(map(str, core_vec)) if core_vec else ''

    octave_cmd = (f"run_fibrosis_generator('{f_type}', {density}, {seed}, {angle_deg}, '{dim_mode}', [{domain_str}], '{shape}', [{core_str}], '{str(full_output_path)}', true, false);")
    cmd = ["octave-cli", "-W", "-q", "--no-gui", "--eval", octave_cmd]

    subprocess.run(cmd, check=True, capture_output=True, text=True, cwd=str(OCTAVE_SCRIPT_DIR))
    return str(final_mesh_path)

def parse_alg_to_grid(mesh_path, conducting_tag=0):
    try:
        df = pd.read_csv(mesh_path, header=None)
        x_coords, y_coords, tags = df.iloc[:, 0].values, df.iloc[:, 1].values, df.iloc[:, 6].values

        unique_x = np.sort(np.unique(x_coords))
        unique_y = np.sort(np.unique(y_coords))
        
        if len(unique_x) < 2 or len(unique_y) < 2:
            return None

        x_idx = np.searchsorted(unique_x, x_coords)
        y_idx = np.searchsorted(unique_y, y_coords)
        
        grid = np.ones((len(unique_y), len(unique_x))) * -1 
        grid[y_idx, x_idx] = tags
        
        conducting_mask = (grid == conducting_tag)
        return conducting_mask
    except Exception:
        return None

# --- PERCOLATION & GEOMETRIC ANALYSIS ---
def run_bfs_percolation(binary_grid, direction='horizontal'):
    """
    Finds the shortest structural path using Breadth-First Search.
    Calculates both the shortest path length and the average path length to the target edge.
    Returns: percolates, path_mask (shortest path), shortest_len, avg_len
    """
    rows, cols = binary_grid.shape
    queue = deque()
    
    distances = np.full((rows, cols), -1.0)
    parent = np.full((rows, cols, 2), -1, dtype=int)
    
    if direction == 'horizontal':
        end_idx = cols - 1
        for r in range(rows):
            if binary_grid[r, 0]:
                queue.append((r, 0))
                distances[r, 0] = 0.0
    else: # vertical
        end_idx = rows - 1
        for c in range(cols):
            if binary_grid[0, c]:
                queue.append((0, c))
                distances[0, c] = 0.0
                
    directions = [(-1, 0), (1, 0), (0, -1), (0, 1)] 
    
    while queue:
        r, c = queue.popleft()
            
        for dr, dc in directions:
            nr, nc = r + dr, c + dc
            if 0 <= nr < rows and 0 <= nc < cols:
                if binary_grid[nr, nc] and distances[nr, nc] == -1.0:
                    distances[nr, nc] = distances[r, c] + 1.0
                    parent[nr, nc] = [r, c]
                    queue.append((nr, nc))
                    
    # Evaluate target edge
    if direction == 'horizontal':
        target_dists = distances[:, end_idx]
        target_coords = [(r, end_idx) for r in range(rows) if target_dists[r] > -1.0]
    else:
        target_dists = distances[end_idx, :]
        target_coords = [(end_idx, c) for c in range(cols) if target_dists[c] > -1.0]
        
    path_mask = np.zeros_like(binary_grid, dtype=bool)
    percolates = len(target_coords) > 0
    
    shortest_len = -1.0
    avg_len = -1.0
    
    if percolates:
        valid_dists = [distances[r, c] for r, c in target_coords]
        shortest_len = np.min(valid_dists)
        avg_len = np.mean(valid_dists)
        
        # Backtrack the absolute shortest path for visualization
        best_node = target_coords[np.argmin(valid_dists)]
        curr = best_node
        while curr[1] != -1:
            path_mask[curr[0], curr[1]] = True
            pr, pc = parent[curr[0], curr[1]]
            if pr == -1 and pc == -1:
                break
            curr = (pr, pc)
            
    return percolates, path_mask, shortest_len, avg_len

# --- FUNCTIONAL CELLULAR AUTOMATA ENGINE ---
def run_functional_ca_analysis(binary_grid, critical_ratio, electrotonic_radius, mismatch_delay):
    """
    Simulates wavefront propagation with functional delays at source-sink mismatches.
    Tracks UDBs, Mismatches, and Activation Times to calculate robust Mean Arrival Time.
    """
    STATE_RESTING = 0
    STATE_EXCITED = 1
    STATE_REFRACTORY = 2
    STATE_FIBROSIS = 3
    
    prop_struct = generate_binary_structure(2, 1) 
    adj_kernel = np.array([[0, 1, 0],
                           [1, 0, 1],
                           [0, 1, 0]])
    
    window_size = 2 * electrotonic_radius + 1
    eval_kernel = np.ones((window_size, window_size), dtype=int)
                             
    rows, cols = binary_grid.shape
    state_grid = np.full((rows, cols), STATE_FIBROSIS, dtype=int)
    state_grid[binary_grid] = STATE_RESTING
    state_grid[binary_grid[:, 0], 0] = STATE_EXCITED
    
    # ACTIVATION TIME MAP (Records the exact timestep each cell activates)
    activation_time_grid = np.full((rows, cols), -1.0)
    activation_time_grid[binary_grid[:, 0], 0] = 0.0
    
    # EXPANSION RATIO HEATMAP (Tracks the maximum source-sink ratio experienced by each cell)
    ratio_heatmap = np.zeros((rows, cols), dtype=float)
    
    # UDB HEATMAP (Binary map of detected unidirectional blocks)
    udb_heatmap = np.zeros((rows, cols), dtype=float) 
    
    # Delay arrays to simulate wave slow-down at isthmuses
    delay_grid = np.zeros((rows, cols), dtype=int)
    evaluated_grid = np.zeros((rows, cols), dtype=bool)
    
    timestep = 0
    
    while True:
        excited_mask = (state_grid == STATE_EXCITED)
        if not np.any(excited_mask):
            break 
            
        resting_mask = (state_grid == STATE_RESTING)
        
        # --- SINK/SOURCE EVALUATION ---
        local_sources = convolve(excited_mask.astype(int), eval_kernel, mode='constant', cval=0)
        local_sinks = convolve(resting_mask.astype(int), eval_kernel, mode='constant', cval=0)
        
        ratios = np.zeros_like(ratio_heatmap)
        valid_eval = excited_mask & (local_sources > 0)
        ratios[valid_eval] = local_sinks[valid_eval] / local_sources[valid_eval]
        ratio_heatmap = np.maximum(ratio_heatmap, ratios)
        
        # Apply delay to newly evaluated cells facing critical mismatch
        newly_excited = excited_mask & (~evaluated_grid)
        if mismatch_delay > 0:
            delay_grid[newly_excited & (ratios >= critical_ratio)] = mismatch_delay
        evaluated_grid[newly_excited] = True
        
        # --- WAVE PROPAGATION (Subject to Delays) ---
        ready_to_propagate = excited_mask & (delay_grid <= 0)
        dilated_wave = maximum_filter(ready_to_propagate, footprint=prop_struct)
        next_excited_mask = resting_mask & (dilated_wave > 0)
        
        # RECORD ACTIVATION TIMES FOR NEWLY EXCITED CELLS
        cells_activating_next = next_excited_mask & (activation_time_grid == -1.0)
        activation_time_grid[cells_activating_next] = timestep + 1.0
        
        # --- UDB DETECTION ---
        caused_excitation = maximum_filter(next_excited_mask, footprint=prop_struct)
        blocked_wave_cells = ready_to_propagate & (~caused_excitation)
        
        active_tissue_mask = (state_grid == STATE_REFRACTORY)
        active_neighbors = convolve(active_tissue_mask.astype(int), adj_kernel, mode='constant', cval=0)
        functional_blocks = blocked_wave_cells & (active_neighbors >= 2)
        udb_heatmap[functional_blocks] = 1.0
        
        # --- ADVANCE STATES ---
        delayed_mask = excited_mask & (delay_grid > 0)
        delay_grid[delayed_mask] -= 1
        
        state_grid[ready_to_propagate] = STATE_REFRACTORY
        state_grid[next_excited_mask] = STATE_EXCITED
        
        timestep += 1
        
    vulnerable_mask = (ratio_heatmap >= critical_ratio)
    
    # CALCULATE ARRIVAL TIMES AT THE RIGHT EDGE
    reached_end_nodes = activation_time_grid[:, -1][activation_time_grid[:, -1] > -1.0]
    
    min_arrival_time = np.min(reached_end_nodes) if len(reached_end_nodes) > 0 else -1.0
    avg_arrival_time = np.mean(reached_end_nodes) if len(reached_end_nodes) > 0 else -1.0
    
    return ratio_heatmap, vulnerable_mask, udb_heatmap, min_arrival_time, avg_arrival_time, activation_time_grid

# --- VISUALIZATION BUILDERS ---
def plot_master_visualization(binary_grid, horiz_path, vert_path, ratio_heatmap, udb_heatmap, activation_grid, critical_ratio, params, save_path):
    """Combines all topological and functional maps into a 3-panel summary figure."""
    fig, axes = plt.subplots(1, 3, figsize=(18, 6), dpi=300)
    fig.suptitle(f"Unified Analysis | Type: {params['fibrosis_type']} | Density: {params['density']} | Seed: {params['seed']}", fontweight='bold')
    
    ax1, ax2, ax3 = axes
    visual_base = np.zeros_like(binary_grid, dtype=float)
    visual_base[binary_grid] = 1.0
    cmap_base = ListedColormap(['#2B2B2B', '#F8F9FA']) # Fibrosis = dark gray, Conducting = off-white

    # --- Plot 1: Percolation Paths ---
    ax1.imshow(visual_base, cmap=cmap_base, origin='lower', interpolation='nearest')
    
    path_overlay = np.zeros_like(binary_grid, dtype=float)
    path_overlay[horiz_path] = 1.0
    path_overlay[vert_path] = 2.0
    path_overlay[horiz_path & vert_path] = 3.0
    path_overlay[path_overlay == 0] = np.nan
    
    cmap_paths = ListedColormap(['#1A80CC', '#8E44AD', '#E63946']) 
    ax1.imshow(path_overlay, cmap=cmap_paths, vmin=1.0, vmax=3.0, origin='lower', interpolation='nearest', alpha=0.9)
    ax1.axis('off')
    ax1.set_title("Shortest BFS Percolation Paths")
    
    legend_elements1 = [Patch(facecolor='#1A80CC', edgecolor='k', label='Horizontal'),
                        Patch(facecolor='#8E44AD', edgecolor='k', label='Vertical')]
    ax1.legend(handles=legend_elements1, loc='upper right', fontsize=8)

    # --- Plot 2: Functional CA (Mismatch + UDB) ---
    ax2.imshow(visual_base, cmap=cmap_base, origin='lower', interpolation='nearest')
    
    mismatch_overlay = np.copy(ratio_heatmap)
    mismatch_overlay[mismatch_overlay < critical_ratio] = np.nan 
    ax2.imshow(mismatch_overlay, cmap='autumn', vmin=critical_ratio, vmax=20.0, origin='lower', alpha=0.8)
    
    udb_overlay = np.copy(udb_heatmap)
    udb_overlay[udb_overlay == 0] = np.nan 
    ax2.imshow(udb_overlay, cmap=ListedColormap(['#00FF00']), origin='lower', alpha=1.0)
    
    vuln_zones_count = np.sum(ratio_heatmap >= critical_ratio)
    udb_count = np.sum(udb_heatmap > 0)
    
    ax2.axis('off')
    ax2.set_title(f"Block Map (Ratio $\\geq$ {critical_ratio}) | Mismatch: {vuln_zones_count} | UDBs: {udb_count}")
    
    legend_elements2 = [Patch(facecolor='#00FF00', edgecolor='k', label='UDB Event'),
                        Patch(facecolor='#E16462', edgecolor='k', label='Mismatch')]
    ax2.legend(handles=legend_elements2, loc='upper right', fontsize=8)

    # --- Plot 3: Activation Time Map ---
    ax3.imshow(visual_base, cmap=cmap_base, origin='lower', interpolation='nearest')
    
    activation_overlay = np.copy(activation_grid)
    activation_overlay[activation_overlay == -1.0] = np.nan # Hide unreached tissue
    
    im3 = ax3.imshow(activation_overlay, cmap='turbo', origin='lower', interpolation='nearest', alpha=0.85)
    ax3.axis('off')
    ax3.set_title("Wavefront Activation Times")
    
    cbar = plt.colorbar(im3, ax=ax3, fraction=0.046, pad=0.04)
    cbar.set_label('Activation Time (Timesteps)', rotation=270, labelpad=15)

    plt.tight_layout()
    plt.savefig(save_path, bbox_inches='tight')
    plt.close(fig)

# --- PARALLEL WORKER ---
def process_single_seed(seed, angle_deg, density, mesh_config, batch_dir, args):
    try:
        local_config = mesh_config.copy()
        local_config["angle_deg"] = angle_deg
        local_config["density"] = density
        local_config["seed"] = seed
        ftype = local_config["fibrosis_type"]

        alg_meshes_dir = batch_dir / "alg_meshes"
        if args.generate_mesh:
            mesh_path = generate_fibrosis_mesh(local_config, alg_meshes_dir)
        else:
            mesh_path = alg_meshes_dir / ftype / f"{ftype}_angle{angle_deg}_density{density:.2f}_seed{seed}.alg"

        conducting_mask = parse_alg_to_grid(mesh_path, conducting_tag=0)
        if conducting_mask is None:
            return {"seed": seed, "error": "Failed to parse mesh."}

        rows, cols = conducting_mask.shape
        
        # Result Dictionary with both min and avg metrics
        res = {
            "fibrosis_type": ftype, "fiber_angle_deg": angle_deg, "density": density, "seed": seed,
            "percolates_horiz": False, "bfs_len_horiz_min": -1.0, "bfs_len_horiz_min_rel": -1.0, "bfs_len_horiz_avg": -1.0, "bfs_len_horiz_avg_rel": -1.0,
            "percolates_vert": False, "bfs_len_vert_min": -1.0, "bfs_len_vert_min_rel": -1.0, "bfs_len_vert_avg": -1.0, "bfs_len_vert_avg_rel": -1.0,
            "max_expansion_ratio": -1.0, "vulnerable_zones_count": 0, "udb_events_count": 0,
            "cv_baseline": 1.0, "cv_unblocked_fastest": -1.0, "cv_unblocked_mean": -1.0,
            "cv_blocked_fastest": -1.0, "cv_blocked_mean": -1.0, "error": None
        }

        horiz_path, vert_path = np.zeros_like(conducting_mask), np.zeros_like(conducting_mask)
        ratio_heatmap, udb_heatmap = np.zeros_like(conducting_mask, dtype=float), np.zeros_like(conducting_mask, dtype=float)
        activation_grid = np.full((rows, cols), -1.0)

        # 2. Percolation
        if args.run_percolation or args.run_ca:
            perc_h, horiz_path, min_len_h, avg_len_h = run_bfs_percolation(conducting_mask, 'horizontal')
            perc_v, vert_path, min_len_v, avg_len_v = run_bfs_percolation(conducting_mask, 'vertical')
            
            res["percolates_horiz"] = perc_h
            if perc_h:
                res["bfs_len_horiz_min"] = float(min_len_h)
                res["bfs_len_horiz_min_rel"] = float(min_len_h) / cols
                res["bfs_len_horiz_avg"] = float(avg_len_h)
                res["bfs_len_horiz_avg_rel"] = float(avg_len_h) / cols
                res["cv_unblocked_fastest"] = cols / float(min_len_h)
                res["cv_unblocked_mean"] = cols / float(avg_len_h)
                
            res["percolates_vert"] = perc_v
            if perc_v:
                res["bfs_len_vert_min"] = float(min_len_v)
                res["bfs_len_vert_min_rel"] = float(min_len_v) / cols
                res["bfs_len_vert_avg"] = float(avg_len_v)
                res["bfs_len_vert_avg_rel"] = float(avg_len_v) / cols

        # 3. Functional CA Engine
        if args.run_ca:
            ratio_heatmap, vuln_mask, udb_heatmap, min_arr_time, avg_arr_time, activation_grid = run_functional_ca_analysis(
                conducting_mask, args.critical_ratio, args.electrotonic_radius, args.mismatch_delay
            )
            res["max_expansion_ratio"] = np.max(ratio_heatmap)
            res["vulnerable_zones_count"] = np.sum(vuln_mask)
            res["udb_events_count"] = np.sum(udb_heatmap > 0)
            
            if min_arr_time > 0:
                res["cv_blocked_fastest"] = cols / float(min_arr_time)
                res["cv_blocked_mean"] = cols / float(avg_arr_time)

        # 4. Master Visualization
        if seed == mesh_config.get("first_seed_in_batch", -1):
            vis_dir = batch_dir / "analysis" / "visualizations" / ftype
            vis_dir.mkdir(parents=True, exist_ok=True)
            vis_path = vis_dir / f"master_map_{ftype}_ang{angle_deg}_den{density:.2f}_seed{seed}.png"
            plot_master_visualization(conducting_mask, horiz_path, vert_path, ratio_heatmap, udb_heatmap, activation_grid, args.critical_ratio, res, vis_path)

        return res
    except Exception as e:
        return {"seed": seed, "error": str(e)}

# --- ORCHESTRATION ---
def main():
    parser = argparse.ArgumentParser(description="Unified Cardiac Fibrosis Structural Analysis.")
    
    # Analysis Toggles
    parser.add_argument("--run_percolation", action="store_true", help="Run BFS structural percolation.")
    parser.add_argument("--run_ca", action="store_true", help="Run Functional Cellular Automata.")
    
    # CA Parameters
    parser.add_argument("--critical_ratio", type=float, default=9.0, help="Source-Sink critical expansion ratio.")
    parser.add_argument("--electrotonic_radius", type=int, default=2, help="Radius for the electrotonic footprint.")
    parser.add_argument("--mismatch_delay", type=int, default=3, help="Timesteps to delay wave at vulnerable isthmuses.")
    
    # Grid & Pipeline Parameters
    parser.add_argument("--ftype", type=str, required=True, choices=['compact', 'interstitial', 'diffuse', 'patchy', 'stochastic'])
    parser.add_argument("--batch_dir", type=str, default=f"unified_batches_{datetime.now().strftime('%Y%m%d_%H%M%S')}")
    parser.add_argument("--workers", type=int, default=os.cpu_count())
    parser.add_argument("--angles", type=int, nargs='+', default=[0])
    parser.add_argument("--min_den", type=float, default=0.05)
    parser.add_argument("--max_den", type=float, default=0.9)
    parser.add_argument("--dens_step", type=float, default=0.05)
    parser.add_argument("--num_seeds", type=int, default=100)
    parser.add_argument("--generate_mesh", action="store_true")
    parser.add_argument("--dim_mode", type=str, default="2D")
    parser.add_argument("--shape", type=str, default="full")
    parser.add_argument("--domain_dims", type=float, nargs='+', default=[0.01, 4.0, 4.0])

    args = parser.parse_args()

    if not args.run_percolation and not args.run_ca:
        print("Error: You must specify at least one analysis flag (--run_percolation or --run_ca).")
        sys.exit(1)

    if args.ftype == 'stochastic':
        args.angles = [0]

    batch_dir = CWD / args.batch_dir / args.shape
    batch_dir.mkdir(parents=True, exist_ok=True)
    setup_logging(log_file=batch_dir / "logs" / f"unified_log_{args.ftype}_{datetime.now().strftime('%Y%m%d_%H%M%S')}.txt")

    densities = np.arange(args.min_den, args.max_den + args.dens_step, args.dens_step).round(3).tolist()
    
    master_seed = 20260101
    rng = np.random.default_rng(master_seed)
    seeds = rng.integers(low=1, high=99999, size=args.num_seeds+1).tolist()
    
    mesh_config = {
        "fibrosis_type": args.ftype, "dim_mode": args.dim_mode, "shape": args.shape,
        "domain_dims": args.domain_dims, "core_dims": [], "first_seed_in_batch": seeds[0]
    }

    results_csv_path = batch_dir / "analysis" / f"unified_results_{args.ftype}.csv"
    results_csv_path.parent.mkdir(parents=True, exist_ok=True)
    
    # Initialize unified CSV header or load existing history
    if not results_csv_path.exists():
        pd.DataFrame(columns=[
            'fibrosis_type', 'fiber_angle_deg', 'density', 'seed', 
            'percolates_horiz', 'bfs_len_horiz_min', 'bfs_len_horiz_min_rel', 'bfs_len_horiz_avg', 'bfs_len_horiz_avg_rel',
            'percolates_vert', 'bfs_len_vert_min', 'bfs_len_vert_min_rel', 'bfs_len_vert_avg', 'bfs_len_vert_avg_rel',
            'max_expansion_ratio', 'vulnerable_zones_count', 'udb_events_count',
            'cv_baseline', 'cv_unblocked_fastest', 'cv_unblocked_mean', 'cv_blocked_fastest', 'cv_blocked_mean'
        ]).to_csv(results_csv_path, index=False)
        completed_df = pd.DataFrame()
    else:
        completed_df = pd.read_csv(results_csv_path)
        logging.info(f"Loaded existing history: {len(completed_df)} records found. Resuming...")

    logging.info("="*60)
    logging.info(f"STARTING UNIFIED STUDY: {args.ftype.upper()}")
    logging.info(f"Workers: {args.workers} | CA Delay: {args.mismatch_delay} ms")
    logging.info("="*60)

    for angle in args.angles:
        for den in densities:
            # 1. Filter out seeds that have already been evaluated
            if not completed_df.empty:
                past_records = completed_df[
                    (completed_df['fiber_angle_deg'] == angle) & 
                    (np.isclose(completed_df['density'], den, atol=1e-4)) &
                    (completed_df['fibrosis_type'] == args.ftype)
                ]
                completed_seeds = set(past_records['seed'].tolist())
                pending_seeds = [s for s in seeds if s not in completed_seeds]
            else:
                pending_seeds = seeds

            # 2. Skip entirely if all seeds are done
            if not pending_seeds:
                logging.info(f"Skipping Angle={angle}°, Density={den:.2f} (All {len(seeds)} seeds already completed).")
                continue

            logging.info(f"Evaluating Angle={angle}°, Density={den:.2f}... ({len(pending_seeds)} pending seeds)")
            futures, results = [], []
            
            with ProcessPoolExecutor(max_workers=args.workers) as executor:
                # Use pending_seeds instead of seeds
                for seed in pending_seeds:
                    futures.append(executor.submit(
                        process_single_seed, seed, angle, den, mesh_config, batch_dir, args
                    ))
                
                # Update tracking variables to reflect pending_seeds length
                completed, step = 0, max(1, len(pending_seeds) // 10)
                for f in as_completed(futures):
                    res = f.result()
                    completed += 1
                    if res.get("error"):
                        logging.error(f"SEED {res['seed']} Failed: {res['error']}")
                    else:
                        results.append(res)
                    if completed % step == 0 or completed == len(pending_seeds):
                        logging.info(f"  -> Processed {completed}/{len(pending_seeds)} seeds.")
            
            if results:
                df_results = pd.DataFrame([{k: v for k, v in r.items() if k != 'error'} for r in results])
                df_results.to_csv(results_csv_path, mode='a', header=False, index=False)
                
                # Update the history dataframe in memory so consecutive runs in the same session know what was just added
                completed_df = pd.concat([completed_df, df_results], ignore_index=True)

    logging.info("ALL UNIFIED TASKS COMPLETED SUCCESSFULLY.")

if __name__ == "__main__":
    main()