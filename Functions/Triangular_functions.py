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