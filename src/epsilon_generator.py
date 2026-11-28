import subprocess
import sys
import pickle
import numpy

from scipy.spatial.distance import pdist, squareform
import pandas as pd
import os
# if not hasattr(numpy, "float_"):
#     numpy.float_ = numpy.float64
# if not hasattr(numpy, "complex_"):
#     numpy.complex_ = numpy.complex128

numpy.float_ = numpy.float64
numpy.complex_ = numpy.complex128
import rbfopt
no_obj = 16
for dp in (100,200):#(1,5,10,50,100):
    if dp >= 200:
        break
    
    case = 7
    folder_name = f"test{case}_Q{dp}"

    loc = 0
    if loc == 1:
        log_dir1 = rf"D:\Facilities_network_optimization\Codes_and_files\separator_network"
    else:
        log_dir1 = rf"/home/pzs0074/separator_network"

    # ============================================================
    # RUN main2.py
    # ============================================================
    def run_main2(ep1, ep2,ep3, p3, p4, it,dp,loc,case, log_file):
        if loc == 1:
            log_dir = rf"{log_dir1}\{folder_name}"
        else:
            log_dir = rf"{log_dir1}/{folder_name}"

        os.makedirs(log_dir, exist_ok=True)

        log_path = os.path.join(log_dir, log_file)

        cmd = [
            sys.executable,
            "-u",
            #rf"{log_dir1}\main{case}s.py" if loc == 1 else rf"{log_dir1}/main{case}s.py",
            rf"{log_dir1}\main02c3.py" if loc == 1 else rf"{log_dir1}/main02c3.py",
            "--ep1", str(ep1),
            "--ep2", str(ep2),
            "--ep3", str(ep3),
            "--p3", str(p3),
            "--p4", str(p4),
            "--it", str(it + 1),
            "--dp", str(dp),
            "--loc", str(loc),
            "--case", str(case),
        ]

        with open(log_path, "w") as f:
            result = subprocess.run(cmd, stdout=f, stderr=subprocess.STDOUT,cwd=log_dir1)

        if result.returncode != 0:
            print(f"main2.py failed. See log: {log_path}")
            with open(log_path, "r") as lf:
                print(lf.read())
            raise RuntimeError("main2.py crashed")


    # ============================================================
    # LOAD PICKLE DATA
    # ============================================================
    def load_obj_data(pkl_file="obj_data.pkl"):
        with open(pkl_file, "rb") as f:
            data = pickle.load(f)

        obj = data["obj"]
        dp = data["dp"]
        obj41 = data["obj41"]
        obj_bounds = data["obj_bounds"]
        return obj, dp, obj41, obj_bounds


    # ============================================================
    # PARETO FILTER
    # penalty points are excluded from Pareto analysis
    # ============================================================
    def find_pareto_front(data, penalty_value=100000.0):
        data = numpy.asarray(data, dtype=float)

        penalty_mask = numpy.all(numpy.isclose(data, penalty_value), axis=1)
        data = data[~penalty_mask]

        if data.shape[0] == 0:
            return numpy.array([], dtype=int), numpy.array([], dtype=int)

        n = data.shape[0]
        is_pareto = numpy.ones(n, dtype=bool)

        for i in range(n):
            for j in range(n):
                if i == j:
                    continue
                if numpy.all(data[j] <= data[i]) and numpy.any(data[j] < data[i]):
                    is_pareto[i] = False
                    break

        pareto_idx = numpy.where(is_pareto)[0]
        non_pareto_idx = numpy.where(~is_pareto)[0]
        return pareto_idx, non_pareto_idx


    # ============================================================
    # TOPSIS
    # ============================================================
    def topsis_scores(vals, weights, eps=1e-12, use_log=True):
        vals = numpy.asarray(vals, dtype=float)
        weights = numpy.asarray(weights, dtype=float)

        # if use_log:
        #     if numpy.any(vals < 0):
        #         raise ValueError("Log-TOPSIS requires nonnegative objective values")
        #     vals = numpy.log1p(vals)
            
        vals = numpy.asarray(vals, dtype=float)
        weights = numpy.asarray(weights, dtype=float)

        denom = numpy.sqrt((vals ** 2).sum(axis=0))
        denom = numpy.where(denom == 0, 1.0, denom)

        r = vals / denom
        weights = weights / (weights.sum() + eps)
        v = r * weights

        # minimization objectives
        ideal_best = numpy.min(v, axis=0)
        ideal_worst = numpy.max(v, axis=0)

        d_best = numpy.sqrt(((v - ideal_best) ** 2).sum(axis=1))
        d_worst = numpy.sqrt(((v - ideal_worst) ** 2).sum(axis=1))

        score = d_worst / (d_best + d_worst + eps)
        return score


    # ============================================================
    # D-CRITIC
    # ============================================================
    def distance_correlation(x, y):
        x = numpy.asarray(x).reshape(-1, 1)
        y = numpy.asarray(y).reshape(-1, 1)

        A = squareform(pdist(x))
        B = squareform(pdist(y))

        A -= A.mean(axis=0)
        A -= A.mean(axis=1)[:, None]
        A += A.mean()

        B -= B.mean(axis=0)
        B -= B.mean(axis=1)[:, None]
        B += B.mean()

        dcov = numpy.sqrt(numpy.mean(A * B))
        dvar_x = numpy.sqrt(numpy.mean(A * A))
        dvar_y = numpy.sqrt(numpy.mean(B * B))

        if dvar_x == 0 or dvar_y == 0:
            return 0.0

        return dcov / numpy.sqrt(dvar_x * dvar_y)


    def dcritic_weights(vals):
        vals = numpy.asarray(vals, dtype=float)

        if vals.ndim != 2 or vals.shape[0] < 2:
            return numpy.ones(vals.shape[1]) / vals.shape[1]

        col_min = vals.min(axis=0)
        col_max = vals.max(axis=0)
        rng = col_max - col_min
        rng = numpy.where(rng == 0, 1.0, rng)

        Z = (vals - col_min) / rng #Normalization
        sigma = Z.std(axis=0) #Standard deviation

        n_crit = Z.shape[1] 
        dcor_mat = numpy.zeros((n_crit, n_crit))

        for i in range(n_crit):
            for j in range(n_crit):
                if i == j:
                    dcor_mat[i, j] = 1.0
                else:
                    dcor_mat[i, j] = distance_correlation(Z[:, i], Z[:, j])

        C = sigma * numpy.sum(1.0 - dcor_mat, axis=1)

        if numpy.allclose(C.sum(), 0):
            return numpy.ones(n_crit) / n_crit

        return C / C.sum()


    # ============================================================
    # EXTRACT OBJECTIVE VALUES FROM obj41
    # ============================================================
    def extract_candidate_vals(obj41, dp):
        keys_for_dp = [k for k in obj41.keys() if k[0] == dp]
        if not keys_for_dp:
            raise KeyError(f"No keys found for dp={dp}. Available keys: {list(obj41.keys())}")

        key = keys_for_dp[0]
        print("Using key:", key)
        return numpy.array(obj41[key], dtype=float)


    # ============================================================
    # SCORE HISTORY
    # penalty rows:
    # - excluded from Pareto/D-CRITIC/TOPSIS
    # - assigned score 0
    # ============================================================
    def compute_scores_from_history(history_vals, penalty_value=100000.0):
        history_vals = numpy.asarray(history_vals, dtype=float)
        n = history_vals.shape[0]

        scores_full = numpy.zeros(n, dtype=float)

        penalty_mask = numpy.all(numpy.isclose(history_vals, penalty_value), axis=1)

        feasible_idx = numpy.where(~penalty_mask)[0]
        feasible_vals_full = history_vals[feasible_idx]

        # Only active objectives participate in Pareto filtering,
        # D-CRITIC weighting, and TOPSIS scoring.
        active_mask = numpy.asarray(active_objective_mask, dtype=bool)
        feasible_vals = feasible_vals_full[:, active_mask]
        n_active = int(active_mask.sum())

        # Full-length weights are returned for reporting.
        # Disabled objective(s) receive exactly zero weight.
        weights_full = numpy.zeros(history_vals.shape[1], dtype=float)

        if feasible_vals.shape[0] == 0:
            weights_full[active_mask] = 1.0 / n_active
            pareto_idx = numpy.array([], dtype=int)
            return scores_full, weights_full, pareto_idx

        if feasible_vals.shape[0] == 1:
            weights_full[active_mask] = 1.0 / n_active
            scores_full[feasible_idx[0]] = 1.0
            pareto_idx = feasible_idx.copy()
            return scores_full, weights_full, pareto_idx

        pareto_idx_local, _ = find_pareto_front(
            feasible_vals,
            penalty_value=penalty_value
        )
        pareto_vals = feasible_vals[pareto_idx_local]

        active_weights = dcritic_weights(pareto_vals)
        feasible_scores = topsis_scores(feasible_vals, active_weights)

        weights_full[active_mask] = active_weights
        scores_full[feasible_idx] = feasible_scores
        pareto_idx = feasible_idx[pareto_idx_local]

        return scores_full, weights_full, pareto_idx


    # ============================================================
    # EPSILON / OBJECTIVE ACTIVATION CONTROLS
    # ============================================================
    absolute_gap_threshold = 0.05

    # Large reporting / solver value used when an epsilon is disabled.
    # This makes the corresponding epsilon constraint effectively inactive.
    disabled_epsilon_value = 1.0e12

    # [objective 1, objective 2, objective 3]
    # Objective 2 will be switched off later if the absolute ep2 range < 0.05.
    active_objective_mask = numpy.array([True, True, True], dtype=bool)
    disable_ep2 = False

    # ============================================================
    # GLOBAL HISTORY OF EVALUATIONS
    # ============================================================
    history_vals = []
    history_eps = []
    history_rows = []   # one row per iteration for Excel export


    import pandas as pd

    def export_iteration_results_to_excel():
        """Export iteration-specific results to Excel."""
        if not history_rows:
            print("No iteration results to export.")
            return
        if loc == 1:
            filename = rf"{log_dir1}\{folder_name}\rbfopt_iteration_results.xlsx"
        else:
            filename = rf"{log_dir1}/{folder_name}/rbfopt_iteration_results.xlsx"

        df = pd.DataFrame(history_rows)
        df.to_excel(filename, index=False)
        print(f"Saved iteration results to: {filename}")

    # ============================================================
    # BLACK-BOX OBJECTIVE FOR RBFOPT
    # x = [ep1, ep2]
    # RBFOpt minimizes, so:
    # - valid point  -> return -score
    # - penalty point -> return +1.0
    # ============================================================
    def opt_model_eps(x):
        global history_vals, history_eps, dp

        ep1 = obj_bound0_max

        # If ep2 is disabled, RBFOpt optimizes ep3 only.
        # ep2 is still passed to main02c3 as a very large number
        # so the epsilon constraint is effectively inactive.
        if disable_ep2:
            ep2 = obj_bound1_max #disabled_epsilon_value
            ep3 = float(x[0])
        else:
            ep2 = float(x[0])
            ep3 = float(x[1])
        

        p3 = 1
        p4 = 2
        it = len(history_vals)

        print(f"\n=== RBFOpt evaluation {it + 1} ===")
        print("ep1 =", ep1)
        print("ep2 =", ep2)
        print("ep3 =", ep3)

        run_main2(ep1, ep2,ep3, p3, p4, it,dp,loc,case, log_file=f"test{case}_iter_{it+1}.log")

        obj, dp, obj41, obj_bounds = load_obj_data("obj_data.pkl")
        vals = extract_candidate_vals(obj41, dp)

        history_vals.append(vals)

        realized_ep1 = float(vals[0])
        realized_ep2 = float(vals[1])
        realized_ep3 = float(vals[2])

        history_eps.append([realized_ep2, realized_ep3])
        # history_eps.append([ep1, ep2])

        augmented_history =  history_vals #anchor_vals +
        history_array = numpy.array(augmented_history, dtype=float)
        print(history_array)

        scores, weights, pareto_idx = compute_scores_from_history(history_array)
        current_score = float(scores[-1])

        is_penalty = numpy.all(numpy.isclose(vals, 100000.0))


        range_ep2 = max(obj_bound1_max - obj_bound1_min, 1.0e-12)
        range_ep3 = max(obj_bound2_max - obj_bound2_min, 1.0e-12)

        # Positive values represent unused epsilon slack.
        # A disabled epsilon contributes zero slack penalty.
        if disable_ep2:
            slack_ep2 = 0.0
            normalized_slack_ep2 = 0.0
        else:
            slack_ep2 = max(ep2 - realized_ep2, 0.0)
            normalized_slack_ep2 = slack_ep2 / range_ep2

        slack_ep3 = max(ep3 - realized_ep3, 0.0)
        normalized_slack_ep3 = slack_ep3 / range_ep3

        epsilon_slack_penalty = (
            normalized_slack_ep2
            + normalized_slack_ep3
        )


        # RBFOpt minimizes
        dfo_objective = -current_score + epsilon_slack_penalty 

        print("vals =", vals)
        print("pareto_idx =", pareto_idx) # 0 is cost obj -1 is sbhr obj and -2 is Fsc obj #pareto_idx-2
        print("weights =", weights)
        print("scores =", scores)
        print("current_score =", current_score)
        print("normalized slack ep2 =", normalized_slack_ep2)
        print("normalized slack ep3 =", normalized_slack_ep3)
        print("epsilon slack penalty =", epsilon_slack_penalty)

        print("DFO objective =", dfo_objective)

        if is_penalty:
            print("Penalty point detected")
            return 1.0
        # Iteration-specific values only
        row = {
            "Iteration": it + 1,
            "Proposed_ep1": ep1,
            "Proposed_ep2": ep2,
            "Proposed_ep3": ep3,
            "Realized_ep1": realized_ep1,
            "Realized_ep2": realized_ep2,
            "Realized_ep3": realized_ep3,
            "Val_1": float(vals[0]),
            "Val_2": float(vals[1]),
            "Val_3": float(vals[2]),
            "Weight_1": float(weights[0]) if len(weights) > 0 else None,
            "Weight_2": float(weights[1]) if len(weights) > 1 else None,
            "Weight_3": float(weights[2]) if len(weights) > 2 else None,
            "Iteration_Score": current_score,
            "Best_Score": max(scores),
            # "Is_Pareto": bool(is_pareto),
            "Is_Penalty": bool(is_penalty),
            "Normalized_Slack_ep2": normalized_slack_ep2,
            "Normalized_Slack_ep3": normalized_slack_ep3,
            "Epsilon_Slack_Penalty": epsilon_slack_penalty,
            "DFO_Objective": dfo_objective,
        }
        history_rows.append(row)

        # Optional: export after every iteration
        export_iteration_results_to_excel()


        return dfo_objective


    # ============================================================
    # OBJECTIVE BOUNDS SOURCE
    # ============================================================
    # False -> generate the objective bounds using the existing
    #          initial single-objective calculations.
    # True  -> skip that initial bound-generation step and use
    #          the objective values entered directly below.
    use_manual_objective_bounds = True

    # Enter the objective bounds directly when
    # use_manual_objective_bounds = True.
    #
    # Objective 1:
    manual_obj_bound0_min = 0.049436955

    manual_obj_bound0_max = 0.875998084


    # Objective 2 / ep2:
    manual_obj_bound1_min = 0.01
    manual_obj_bound1_max = 0.010000499999999893

    # Objective 3 / ep3:
    manual_obj_bound2_min = 1.8251123629048034
    manual_obj_bound2_max = 138.0964203181152


    # ============================================================
    # INITIAL / MANUAL OBJECTIVE BOUNDS
    # ============================================================
    import numpy as np

    def is_dominated(point, other):
        """
        Return True if 'point' is dominated by 'other'.

        Minimization problem:
        other is no worse in all objectives and better in at least one.
        """
        return (
            np.all(other <= point)
            and np.any(other < point)
        )


    def get_nondominated_indices(points):
        """
        points: numpy array with shape (n_points, n_objectives)
        returns indices of non-dominated rows
        """
        n = points.shape[0]
        is_nondominated = np.ones(n, dtype=bool)

        for i in range(n):
            for j in range(n):
                if i == j:
                    continue

                if is_dominated(points[i], points[j]):
                    is_nondominated[i] = False
                    break

        return np.where(is_nondominated)[0]


    if use_manual_objective_bounds:
        # ========================================================
        # MANUAL MODE
        # ========================================================
        # Skip run_main2(... p3=0, p4=1 ...) and do not load
        # objective bounds from obj_data.pkl.
        #
        # The values supplied above become the bounds directly.

        obj_bound0_min = float(manual_obj_bound0_min)
        obj_bound0_max = float(manual_obj_bound0_max)

        obj_bound1_min = float(manual_obj_bound1_min)
        obj_bound1_max = float(manual_obj_bound1_max)

        obj_bound2_min = float(manual_obj_bound2_min)
        obj_bound2_max = float(manual_obj_bound2_max)

        # Basic checks
        if obj_bound0_max < obj_bound0_min:
            raise ValueError(
                "manual_obj_bound0_max must be >= manual_obj_bound0_min"
            )

        if obj_bound1_max < obj_bound1_min:
            raise ValueError(
                "manual_obj_bound1_max must be >= manual_obj_bound1_min"
            )

        if obj_bound2_max < obj_bound2_min:
            raise ValueError(
                "manual_obj_bound2_max must be >= manual_obj_bound2_min"
            )

        # These are only needed by the automatic anchor-point logic.
        # In manual mode, RBFOpt performs its own initialization.
        obj = None
        obj41 = None
        obj_bounds = None
        nondominated_o_values = []
        max_obj2 = obj_bound1_max
        max_obj3 = obj_bound2_max

        init_node_pos = None
        init_node_val = None

        print("\nUsing manually specified objective bounds.")

    else:
        # ========================================================
        # AUTOMATIC MODE
        # ========================================================
        # Existing behavior: run the initial calculations and
        # determine objective bounds from nondominated solutions.

        p3 = 0
        p4 = 1
        ep1 = 0
        ep2 = 0
        ep3 = 0
        it = -1

        run_main2(
            ep1,
            ep2,
            ep3,
            p3,
            p4,
            it,
            dp,
            loc,
            case,
            log_file=f"test{case}.log"
        )

        obj, dp, obj41, obj_bounds = load_obj_data("obj_data.pkl")

        # --------------------------------------------------
        # Build candidate objective vectors
        # Each row = [objective 1, objective 2, objective 3]
        # --------------------------------------------------
        candidate_rows = []

        for o in range(1, no_obj):
            vals = np.array(
                [
                    obj[dp, 1, o],
                    obj[dp, 2, o],
                    obj[dp, 3, o],
                ],
                dtype=float
            )

            # Remove failed/penalty solutions
            if np.all(np.isfinite(vals)) and np.all(vals <= 10000):
                candidate_rows.append((o, vals))

        if not candidate_rows:
            raise ValueError(
                f"No valid solutions found for dp={dp}"
            )

        candidate_o_values = [
            row[0]
            for row in candidate_rows
        ]

        candidate_points = np.array(
            [
                row[1]
                for row in candidate_rows
            ],
            dtype=float
        )

        max_obj2 = np.max(candidate_points[:, 1])
        max_obj3 = np.max(candidate_points[:, 2])

        # --------------------------------------------------
        # Keep only non-dominated solutions
        # --------------------------------------------------
        nd_idx = get_nondominated_indices(
            candidate_points
        )

        nondominated_o_values = [
            candidate_o_values[i]
            for i in nd_idx
        ]

        nondominated_points = candidate_points[
            nd_idx
        ]

        # --------------------------------------------------
        # Use non-dominated solutions for epsilon bounds
        # --------------------------------------------------
        obj_bound0_values = nondominated_points[:, 0]
        obj_bound1_values = nondominated_points[:, 1]
        obj_bound2_values = nondominated_points[:, 2]

        obj_bound0_max = np.max(obj_bound0_values)
        obj_bound0_min = np.min(obj_bound0_values)

        obj_bound1_max = np.max(obj_bound1_values)
        obj_bound1_min = np.min(obj_bound1_values)

        obj_bound2_max = np.max(obj_bound2_values)
        obj_bound2_min = np.min(obj_bound2_values)


    # ============================================================
    # CHECK WHETHER ep2 SHOULD BE DISABLED
    # ============================================================
    # Absolute gap, NOT relative gap.
    absolute_gap_ep2 = abs(
        obj_bound1_max - obj_bound1_min
    )

    disable_ep2 = (
        absolute_gap_ep2
        < absolute_gap_threshold
    )

    if disable_ep2:
        active_objective_mask = numpy.array(
            [True, False, True],
            dtype=bool
        )
    else:
        active_objective_mask = numpy.array(
            [True, True, True],
            dtype=bool
        )

    print("\nBounds:")
    print(
        "objective 1 in",
        (obj_bound0_min, obj_bound0_max)
    )
    print(
        "ep2 in",
        (obj_bound1_min, obj_bound1_max)
    )
    print(
        "ep3 in",
        (obj_bound2_min, obj_bound2_max)
    )

    print(
        "Absolute gap for objective 2 =",
        absolute_gap_ep2
    )
    print(
        "ep2 disabled =",
        disable_ep2
    )
    print(
        "Active objective mask =",
        active_objective_mask
    )


    # ============================================================
    # INITIAL RBFOPT ANCHOR POINTS
    # ============================================================
    penalty_value = 100000.0

    if use_manual_objective_bounds:
        # No initial objective-bound runs were performed, therefore
        # no objective-derived anchor points are available.
        #
        # RBFOpt will generate its own initialization points.
        init_node_pos = None
        init_node_val = None

    else:
        anchor_rows = []

        for o in nondominated_o_values:
            vals = numpy.array(
                [
                    obj[dp, 1, o],
                    obj[dp, 2, o],
                    obj[dp, 3, o],
                ],
                dtype=float
            )

            if disable_ep2:
                eps_pos = numpy.array(
                    [
                        min(
                            obj_bounds[3, o],
                            max_obj3
                        ),
                    ],
                    dtype=float
                )

            else:
                eps_pos = numpy.array(
                    [
                        min(
                            obj_bounds[2, o],
                            max_obj2
                        ),
                        min(
                            obj_bounds[3, o],
                            max_obj3
                        ),
                    ],
                    dtype=float
                )

            if not numpy.all(
                numpy.isfinite(vals)
            ):
                continue

            if not numpy.all(
                numpy.isfinite(eps_pos)
            ):
                continue

            if numpy.all(
                numpy.isclose(
                    vals,
                    penalty_value
                )
            ):
                continue

            anchor_rows.append(
                (
                    o,
                    vals,
                    eps_pos
                )
            )

        if not anchor_rows:
            raise ValueError(
                f"No valid anchor solutions found for dp={dp}"
            )

        anchor_vals_array = numpy.array(
            [
                row[1]
                for row in anchor_rows
            ],
            dtype=float
        )

        init_node_pos = numpy.array(
            [
                row[2]
                for row in anchor_rows
            ],
            dtype=float
        )

        # Estimate MCDA scores of the anchor points
        (
            anchor_scores,
            anchor_weights,
            anchor_pareto_idx
        ) = compute_scores_from_history(
            anchor_vals_array,
            penalty_value=penalty_value
        )

        # RBFOpt minimizes, while the black-box returns -score.
        init_node_val = -anchor_scores


    # ============================================================
    # RBFOPT SETUP
    # ============================================================
    if disable_ep2:
        # ep2 is inactive; optimize ep3 only.
        bb = rbfopt.RbfoptUserBlackBox(
            1,
            numpy.array([obj_bound2_min], dtype=float),
            numpy.array([obj_bound2_max], dtype=float),
            ['R'],
            opt_model_eps
        )
    else:
        bb = rbfopt.RbfoptUserBlackBox(
            2,
            numpy.array([obj_bound1_min, obj_bound2_min], dtype=float),
            numpy.array([obj_bound1_max, obj_bound2_max], dtype=float),
            ['R', 'R'],
            opt_model_eps
        )

    if loc == 1:

        settings = rbfopt.RbfoptSettings(
            minlp_solver_path='C:/Users/pzs0074/Downloads/COIN-OR-1.8.0-win32-msvc12/COIN-OR/win32-msvc12/bin/bonmin.exe',
            nlp_solver_path='C:/Users/pzs0074/Downloads/COIN-OR-1.8.0-win32-msvc12/COIN-OR/win32-msvc12/bin/ipopt.exe',
            max_evaluations= 25
        )
    if loc == 0:
        hpc_path = "/home/pzs0074/coinbrew/dist/bin"
        settings = rbfopt.RbfoptSettings(
            minlp_solver_path=os.path.join(hpc_path, "bonmin"),
            nlp_solver_path=os.path.join(hpc_path, "ipopt"),
            max_evaluations=25
        )


  
    if use_manual_objective_bounds:
        # No objective-derived anchor points were generated.
        alg = rbfopt.RbfoptAlgorithm(
            settings,
            bb,
            do_init_strategy=True
        )
    else:
        alg = rbfopt.RbfoptAlgorithm(
            settings,
            bb,
            init_node_pos=init_node_pos,
            init_node_val=init_node_val,
            do_init_strategy=True
        )
    val, x, itercount, evalcount, fast_evalcount = alg.optimize()

    print("\n=== Final RBFOpt result ===")
    print("best objective returned =", val)

    if disable_ep2:
        print("best ep2 =", disabled_epsilon_value, "(disabled)")
        print("best ep3 =", x[0])
    else:
        print("best ep2 =", x[0])
        print("best ep3 =", x[1])

    print("best TOPSIS score =", -val)

    if len(history_vals) > 0:
        history_array = numpy.array(history_vals, dtype=float)
        scores, weights, pareto_idx = compute_scores_from_history(history_array)

        best_idx = int(numpy.argmax(scores))
        print("\n=== Best evaluated point from history ===")
        print("best history index =", best_idx)
        print("best history ep2 =", history_eps[best_idx][0])
        print("best history ep3 =", history_eps[best_idx][1])
        print("best history vals =", history_vals[best_idx])
        print("best history score =", scores[best_idx])