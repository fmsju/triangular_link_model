import numpy as np

from quspin.operators import hamiltonian, quantum_LinearOperator


def generate_triangular_indices(Lx, Ly):
    """
    Generates link indices la (horizontal), lb (diagonal to right), lc (diagonal to left)
    plus boundary links la_right and lc_up for a triangular lattice.
    """
    la, lb, lc = [], [], []
    
    for i in range(Ly):
        for j in range(Lx):
            base = j * 3 + i * (Lx * 3) + i
            la.append(base)       # a link (horizontal)
            lb.append(base + 1)   # b link (diagonal to right)
            lc.append(base + 2)   # c link (diagonal to left)
    
    # Boundary links
    lc_right = [(Lx - 1) * 3 + i * (Lx * 3) + i + 3 for i in range(Ly)]
    la_up = [lc_right[-1] + (j + 1) for j in range(Lx)]
    
    return la, lb, lc, la_up, lc_right

def calculate_total_links(Lx, Ly):
    """Calculates total number of links L for the specific triangular boundary."""
    return Lx * Ly * 3 + Ly + Lx


def build_gauss_law_operators(la, lb, lc, lc_right, la_up, Lx, Ly, basis):
    """
    Builds Gauss law operators for corners, boundaries, and bulk.
    Returns a dictionary of operators: {'corner', 'uplow', 'leri', 'bulk'}
    """
    ops = {}
    
    # Corner charges (always present)
    static_corner= [
                            # lower left and upper right => non-zero for fully flippable; 3 links
                            ["z", [[1, lc[0]]]], ["z", [[1, lb[0]]]], ["z", [[1, la[0]]]], ["z", [[-1, la_up[-1]]]], ["z", [[-1, lb[-1]]]], ["z", [[-1, lc_right[-1]]]],
                            # upper left and lower right => zero for fully flippable; 2 links
                            ["z", [[1, la[Lx*Ly - Lx]]]], ["z", [[-1, la_up[0]]]], ["z", [[-1, lc[Lx-1]]]], ["z", [[1, lc_right[0]]]],] 
    ops['corner'] = quantum_LinearOperator(static_corner, basis=basis, dtype=np.float64,check_symm=False, check_herm=False, check_pcon=False)
    
    # Upper & lower boundary (only if Lx > 1)
    if Lx > 1:
        static_uplow = [
            #upper boundary
            ["z", [[1, la_up[i]] for i in range(len(la_up)-1)]],
            ["z", [[-1, la_up[i+1]] for i in range(len(la_up)-1)]],
            ["z", [[1, lb[Lx*(Ly-1)+i]] for i in range(len(la_up)-1)]],
            ["z", [[1, lc[Lx*(Ly-1)+i+1]] for i in range(len(la_up)-1)]],
            #lower boundary
            ["z", [[1, la[i]] for i in range(Lx-1)]],
            ["z", [[-1, la[i+1]] for i in range(Lx-1)]],
            ["z", [[-1, lc[i+1]] for i in range(Lx-1)]],
            ["z", [[-1, lb[i+1]] for i in range(Lx-1)]],]
        ops['uplow'] = quantum_LinearOperator(static_uplow, basis=basis, dtype=np.float64,check_symm=False, check_herm=False, check_pcon=False)
    
    # Left & right boundary (only if Ly > 1)
    if Ly > 1:
        static_leri = [
            #left boundary
            ["z", [[1, lc[Lx*i]] for i in range(Ly-1)]],
            ["z", [[-1, lc[Lx*(i+1)]] for i in range(Ly-1)]],
            ["z", [[-1, la[Lx*(i+1)]] for i in range(Ly-1)]],
            ["z", [[-1, lb[Lx*(i+1)]] for i in range(Ly-1)]],
            #right boundary
            ["z", [[1, lc_right[i]] for i in range(Ly-1)]],
            ["z", [[-1, lc_right[i+1]] for i in range(Ly-1)]],
            ["z", [[1, la[Lx*(i+2)-1]] for i in range(Ly-1)]],
            ["z", [[1, lb[Lx*(i+1)-1]] for i in range(Ly-1)]],]
        ops['leri'] = quantum_LinearOperator(static_leri, basis=basis, dtype=np.float64,check_symm=False, check_herm=False, check_pcon=False)
    
    # Bulk (only if Lx > 1 and Ly > 1)
    if Lx > 1 and Ly > 1:
        static_bulk = [
            ["z", [[1, la[(i+1)*Lx + j]] for i in range(Ly-1) for j in range(Lx-1)]],
            ["z", [[1, lb[i*Lx + j]] for i in range(Ly-1) for j in range(Lx-1)]],
            ["z", [[1, lc[i*Lx + j+1]] for i in range(Ly-1) for j in range(Lx-1)]],
            ["z", [[-1, la[(i+1)*Lx + j+1]] for i in range(Ly-1) for j in range(Lx-1)]],
            ["z", [[-1, lb[(i+1)*Lx + j+1]] for i in range(Ly-1) for j in range(Lx-1)]],
            ["z", [[-1, lc[(i+1)*Lx + j+1]] for i in range(Ly-1) for j in range(Lx-1)]],]
        ops['bulk'] = quantum_LinearOperator(static_bulk, basis=basis, dtype=np.float64,check_symm=False, check_herm=False, check_pcon=False)
    
    return ops

def build_rk_hamiltonian_terms_J(J, la, lb, lc, lc_right, la_up, Lx, Ly):
    """
    Constructs J_A and J_B lists directly using the same index logic as Gauss law.
    Returns:
        J_A_list (list): List of terms for J_A: [[-J, idx1_a, idx2_a, idx3_a], ...]
        J_B_list (list): List of terms for J_B: [[-J, idx1_b, idx2_b, idx3_b], ...]
    """
    J_A_list = []
    J_B_list = []
    
    for i in range(Ly):
        for j in range(Lx):
            # --- J_A Term ---
            # Links: la, lc of next site, lb
            
            idx1_a = la[i*(Lx-1) + i + j]
            
            if j < Lx - 1:
                idx2_a = lc[i*(Lx-1) + i + j+1]
            else:                                   # with boundary check
                idx2_a = lc_right[i]
            
            idx3_a = lb[i*(Lx-1) + i + j]
            
            J_A_list.append([-J, idx1_a, idx2_a, idx3_a])
            
            # --- J_B Term ---
            # Links: lb, la of site above, lc
            
            idx1_b = lb[i*(Lx-1) + i + j]
            
            if i < Ly - 1:
                idx2_b = la[(i+1)*(Lx-1) + (i+1) + j]
            else:                                       # with boundary check
                idx2_b = la_up[j]
            
            idx3_b = lc[i*(Lx-1) + i + j]
            
            J_B_list.append([-J, idx1_b, idx2_b, idx3_b])
            
    return J_A_list, J_B_list

def build_rk_hamiltonian_terms_Jl(Jl, la, lb, lc, lc_right, la_up, Lx, Ly):
    """
    Constructs Jl_A and Jl_B lists directly using the same index logic as Gauss law.
    Returns:
        Jl_A_list1 (list): List of terms for J_A: [[-J, idx1_a, idx2_a, idx3_a], ...]
        Jl_B_list1 (list): List of terms for J_B: [[-J, idx1_b, idx2_b, idx3_b], ...]
    """
    Jl_A_list1 = []
    Jl_A_list2 = []
    Jl_A_list3 = []
    Jl_B_list1 = []
    Jl_B_list2 = []
    Jl_B_list3 = []
    
    for i in range(Ly):
        for j in range(Lx):
            # --- J_A Term ---
            # Links: la, lc of next site, lb
            
            idx1_a = la[i*(Lx-1) + i + j]
            
            if j < Lx - 1:
                idx2_a = lc[i*(Lx-1) + i + j+1]
            else:                                   # with boundary check
                idx2_a = lc_right[i]
            
            idx3_a = lb[i*(Lx-1) + i + j]
            
            Jl_A_list1.append([Jl, idx1_a, idx2_a])
            Jl_A_list2.append([-Jl, idx1_a, idx3_a])
            Jl_A_list3.append([-Jl, idx2_a, idx3_a])
            
            # --- J_B Term ---
            # Links: lb, la of site above, lc
            
            idx1_b = lb[i*(Lx-1) + i + j]
            
            if i < Ly - 1:
                idx2_b = la[(i+1)*(Lx-1) + (i+1) + j]
            else:                                       # with boundary check
                idx2_b = la_up[j]
            
            idx3_b = lc[i*(Lx-1) + i + j]
            
            Jl_B_list1.append([-Jl, idx1_b, idx2_b])
            Jl_B_list2.append([-Jl, idx1_b, idx3_b])
            Jl_B_list3.append([Jl, idx2_b, idx3_b])
            
    return Jl_A_list1, Jl_A_list2, Jl_A_list3, Jl_B_list1, Jl_B_list2, Jl_B_list3


def filter_zero_charge_states(V, E, gauss_ops, Lx, Ly, threshold=0.01):
    """
    Filters eigenvectors V to keep only those in the zero charge sector.
    
    Args:
        V (ndarray): Eigenvectors matrix (N_states x k_computed).
        E (ndarray): Eigenvalues array (k_computed,).
        gauss_ops (dict): Dictionary of Gauss law operators.
        Lx, Ly (int): Lattice dimensions.
        threshold (float): Tolerance for charge violation.
        
    Returns:
        valid_indices (list): Indices in the computed subset [0...k-1].
        valid_energies (list): Corresponding energies.
        valid_vectors (list): Corresponding eigenvectors.
    """
    valid_indices = []
    valid_energies = []
    valid_vectors = []
    
    # Determine which operators to check
    checks = []
    checks.append('corner')
        
    if Lx > 1:
        checks.append('uplow')
    if Ly > 1:
        checks.append('leri')
    if Lx > 1 and Ly > 1:
        checks.append('bulk')
    
    if not checks:
        # If no checks, all states are valid
        return list(range(len(E))), list(E), [V[:, i] for i in range(len(E))]

    num_states = V.shape[1]
    
    for i in range(num_states):
        psi = V[:, i]
        is_valid = True
        
        for op_name in checks:
            if op_name not in gauss_ops:
                continue
            op = gauss_ops[op_name]
            # Calculate <psi| Op |psi>
            overlap = np.abs(np.vdot(psi, op * psi))
            
            if overlap >= threshold:
                is_valid = False
                break
        
        if is_valid:
            valid_indices.append(i)
            valid_energies.append(E[i])
            valid_vectors.append(psi)
            
    return valid_indices, valid_energies, valid_vectors


def resolve_energy_spectrum(Lambda_flat, E_flat):
    """
    Reshapes flat lists of Lambda and Energies into a structured spectrum.
    
    Input:
        Lambda_flat (list): Flat list of Lambda values (e.g., [0.0, 0.0, 0.2, 0.2, 0.2])
        E_flat (list): Flat list of energies corresponding to Lambda_flat.
        
    Output:
        Lambda_unique (np.ndarray): Sorted unique Lambda values.
        E_spectrum (np.ndarray): 2D array of shape (num_states, num_lambda_steps).
                                 E_spectrum[i, j] is the energy of the i-th state at Lambda[j].
                                 Missing states are filled with NaN.
    """
    if len(Lambda_flat) == 0:
        return np.array([]), np.array([])

    # 1. Identify unique Lambda steps and count states per step
    # We assume Lambda_flat is sorted by step (all 0.0s, then all 0.2s, etc.)
    unique_lambdas = []
    counts = []
    
    if len(Lambda_flat) > 0:
        current_l = Lambda_flat[0]
        count = 0
        
        for l in Lambda_flat:
            if l == current_l:
                count += 1
            else:
                unique_lambdas.append(current_l)
                counts.append(count)
                current_l = l
                count = 1
        unique_lambdas.append(current_l)
        counts.append(count)
    
    unique_lambdas = np.array(unique_lambdas)
    max_states = max(counts)
    n_steps = len(unique_lambdas)
    
    # 2. Build the 2D array
    # Initialize with NaN
    E_spectrum = np.full((max_states, n_steps), np.nan)
    
    idx = 0
    for step_idx, count in enumerate(counts):
        # Extract the chunk for this step
        chunk = E_flat[idx : idx + count]
        
        # Place into the column
        E_spectrum[:count, step_idx] = chunk
        
        idx += count
        
    return unique_lambdas, E_spectrum


import os
from datetime import datetime

def save_results(Lx, Ly, L, Lambda, E_Λ, V0_J, base_path="C:/Users/jjuli/PhD_codes"):
    """
    Saves results to a timestamped file in a configuration-specific folder.
    
    Folder Structure:
    base_path/
    └── Triang_ED_data/
        └── Lx{Lx}_Ly{Ly}_L{L}/
            └── run_YYYYMMDD_HHMMSS.npz
    """
    # 1. Define the target directory
    config_folder = f"Lx{Lx}_Ly{Ly}_L{L}"
    full_dir = os.path.join(base_path, "Data evaluation", "Triang_ED_data", config_folder)
    
    # 2. Create the directory if it doesn't exist
    os.makedirs(full_dir, exist_ok=True)
    
    # 3. Generate timestamped filename
    timestamp = datetime.now().strftime("%Y%m%d_%H%M%S")
    filename = f"run_{timestamp}.npz"
    filepath = os.path.join(full_dir, filename)
    
    # 4. Save the data
    # Note: V0_J is a list of arrays, so we use dtype=object
    np.savez(filepath, 
             Lambda=np.array(Lambda), 
             Energies=np.array(E_Λ), 
             States=np.array(V0_J, dtype=object))
    
    print(f"✓ Saved to: {filepath}")
    return filepath