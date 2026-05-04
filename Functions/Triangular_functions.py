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





def _get_JB_indices(la, lb, lc, la_up, Lx, Ly, i, j):
    """
    Helper to get indices for J_B term at (i, j).
    """
    idx1 = lb[i*(Lx-1)+i+j] # e -> lb
    # Handle boundary for d -> lc
    if i < Ly - 1:
        idx2 = lc[(i+1)*(Lx-1)+(i+1)+j]
    else:
        idx2 = lc_up[j]
        idx3 = la[i*(Lx-1)+i+j] # f -> la
    return idx1, idx2, idx3

def build_rk_hamiltonian_terms(J, la, lb, lc, la_right, lc_up, Lx, Ly):
    """
    Constructs the static lists for the RK Hamiltonian (J_A and J_B terms).
    Returns (J_A_list, J_B_list).
    """
    J_A_list = []
    J_B_list = []
    
    for i in range(Ly):
        for j in range(Lx):
            # J_A term: [[-J, idx1, idx2, idx3], ...]
            idx1, idx2, idx3 = _get_JA_indices(la, lb, lc, la_right, Lx, Ly, i, j)
            J_A_list.append([-J, idx1, idx2, idx3])
            
            # J_B term: [[-J, idx1, idx2, idx3], ...]
            idx1, idx2, idx3 = _get_JB_indices(la, lb, lc, lc_up, Lx, Ly, i, j)
            J_B_list.append([-J, idx1, idx2, idx3])
            
    return J_A_list, J_B_list

def filter_zero_charge_states(V, gauss_ops, Lx, Ly, threshold=0.01):
    """
    Filters eigenvectors V to keep only those in the zero charge sector.
    Uses the operators in gauss_ops dictionary.
    Returns a list of indices of valid states.
    """
    valid_indices = []
    
    # Determine which operators to check based on lattice size
    checks = ['corner']
    if Lx > 1:
        checks.append('uplow')
    if Ly > 1:
        checks.append('leri')
    if Lx > 1 and Ly > 1:
        checks.append('bulk')
        
    for i in range(len(V.T)): # Iterate over columns (eigenvectors)
        psi = V[:, i]
        is_valid = True
        
        for op_name in checks:
            op = gauss_ops[op_name]
            psi_op = op * psi
            # Check overlap: |<psi|Op|psi>| < threshold
            if np.abs(np.dot(psi, psi_op)) >= threshold:
                is_valid = False
                break
        
        if is_valid:
            valid_indices.append(i)
            
    return valid_indices