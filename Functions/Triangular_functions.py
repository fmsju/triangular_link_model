def generate_triangular_indices(Lx, Ly):
    """
    Generates link indices a, b, c for the triangular lattice,
    plus boundary links a_right and c_up.
    """
    a, b, c = [], [], []
    
    for i in range(Ly):
        for j in range(Lx):
            base = j * 3 + i * (Lx * 3) + i
            a.append(base)       # was f
            b.append(base + 1)   # was e
            c.append(base + 2)   # was d
    
    a_right = [(Lx - 1) * 3 + i * (Lx * 3) + i + 3 for i in range(Ly)]
    c_up = [a_right[-1] + (i + 1) for i in range(Lx)]
    
    return a, b, c, a_right, c_up

def calculate_total_links(Lx, Ly):
    """Calculates total number of links L for the specific triangular boundary."""
    return Lx * Ly * 3 + Ly + Lx


def build_gauss_law_operators(la, lb, lc, la_right, lc_up, Lx, Ly, basis):
    """Build Gauss law operators for corners, boundaries, and bulk."""
    from quspin.operators import quantum_LinearOperator
    
    ops = {}
    
    # Corner charges (always present)
    static_corner = [
        ["z", [[1, lc[0]]]],
        ["z", [[1, lb[0]]]],
        ["z", [[1, la[0]]]],
        ["z", [[-1, lc_up[-1]]]],
        ["z", [[-1, lb[-1]]]],
        ["z", [[-1, la_right[-1]]]],
        ["z", [[1, la[Lx*Ly - Lx]]]],
        ["z", [[-1, lc_up[0]]]],
        ["z", [[-1, lc[Lx-1]]]],
        ["z", [[1, la_right[0]]]],
    ]
    ops['corner'] = quantum_LinearOperator(
        static_corner, basis=basis, dtype=np.float64,
        check_symm=False, check_herm=False, check_pcon=False
    )
    
    # Upper & lower boundary (only if Lx > 1)
    if Lx > 1:
        static_uplow = [
            ["z", [[1, lc_up[i]] for i in range(len(lc_up)-1)]],
            ["z", [[-1, lc_up[i+1]] for i in range(len(lc_up)-1)]],
            ["z", [[1, lb[Lx*(Ly-1)+i]] for i in range(len(lc_up)-1)]],
            ["z", [[1, la[Lx*(Ly-1)+i+1]] for i in range(len(lc_up)-1)]],
            ["z", [[1, lc[i]] for i in range(Lx-1)]],
            ["z", [[-1, lc[i+1]] for i in range(Lx-1)]],
            ["z", [[-1, la[i+1]] for i in range(Lx-1)]],
            ["z", [[-1, lb[i+1]] for i in range(Lx-1)]],
        ]
        ops['uplow'] = quantum_LinearOperator(
            static_uplow, basis=basis, dtype=np.float64,
            check_symm=False, check_herm=False, check_pcon=False
        )
    
    # Left & right boundary (only if Ly > 1)
    if Ly > 1:
        static_leri = [
            ["z", [[1, la[Lx*i]] for i in range(Ly-1)]],
            ["z", [[-1, la[Lx*(i+1)]] for i in range(Ly-1)]],
            ["z", [[-1, lc[Lx*(i+1)]] for i in range(Ly-1)]],
            ["z", [[-1, lb[Lx*(i+1)]] for i in range(Ly-1)]],
            ["z", [[-1, lb[Lx*(i+1)-1]] for i in range(Ly-1)]],
            ["z", [[-1, la_right[i]] for i in range(Ly-1)]],
            ["z", [[-1, lc[Lx*(i+2)-1]] for i in range(Ly-1)]],
            ["z", [[1, la_right[i+1]] for i in range(Ly-1)]],
        ]
        ops['leri'] = quantum_LinearOperator(
            static_leri, basis=basis, dtype=np.float64,
            check_symm=False, check_herm=False, check_pcon=False
        )
    
    # Bulk (only if Lx > 1 and Ly > 1)
    if Lx > 1 and Ly > 1:
        static_bulk = [
            ["z", [[1, lb[i*(Lx-1)+i+j]] for i in range(Ly-1) for j in range(Lx-1)]],
            ["z", [[1, la[i*(Lx-1)+i+(j+1)]] for i in range(Ly-1) for j in range(Lx-1)]],
            ["z", [[1, lc[(i+1)*(Lx-1)+(i+1)+j]] for i in range(Ly-1) for j in range(Lx-1)]],
            ["z", [[-1, lc[(i+1)*(Lx-1)+(i+1)+(j+1)]] for i in range(Ly-1) for j in range(Lx-1)]],
            ["z", [[-1, lb[(i+1)*(Lx-1)+(i+1)+(j+1)]] for i in range(Ly-1) for j in range(Lx-1)]],
            ["z", [[-1, la[(i+1)*(Lx-1)+(i+1)+(j+1)]] for i in range(Ly-1) for j in range(Lx-1)]],
        ]
        ops['bulk'] = quantum_LinearOperator(
            static_bulk, basis=basis, dtype=np.float64,
            check_symm=False, check_herm=False, check_pcon=False
        )
    
    return ops