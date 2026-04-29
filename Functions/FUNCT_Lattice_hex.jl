function Lattice(Lx,Ly)
    L = Lx*Ly * 2; # needed links (+Ly accounting for the extra links on the right boundary)

    ## plaquette numbering
    lx= range(0,Lx-1)
    ly = range(0,Ly-1)
    a=[]
    b=[]
    for i in ly, j in lx
        aij = j*2+i*(Lx)*2+1
        bij = j*2+i*(Lx)*2+1+1
        push!(a,aij)
        push!(b,bij)
    end
    return a,b,L
end;
