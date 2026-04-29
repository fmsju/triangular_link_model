#Functions for constructing a hexagonal lattice with atompairs with atom distance η and angle γ on a and b sites and (next) nearest neighbour distances in directions j={d,e,f} and angles Θ={Θd,Θe,Θf}; The interaction distances depend on the position of the excitation in the interacting pairs: both in the lower/left = jll, both in the upper/right = uu, or one in the left/lower and one in the upper/right = ul or lu
function Lattice(Lx,Ly)
    L = Lx*Ly * 2; # needed links (+Ly accounting for the extra links on the right boundary)

    ## Link numbers of directions d, e, f
    lx= range(0,Lx-1)
    ly = range(0,Ly-1)
    a=[]
    b=[]
    for i in ly, j in lx
        aij = j*2+i*Lx*2+1
        bij = j*2+i*Lx*2+1+1
        push!(a,aij)
        push!(b,bij)
    end
    return a,b,L
end;

function NN(j,Θ,η,γ)
    jul = sqrt((j*cos(Θ)-η*cos(γ))^2 + (j*sin(Θ)-η*sin(γ))^2)
    jlu = sqrt((j*cos(Θ)+η*cos(γ))^2 + (j*sin(Θ)+η*sin(γ))^2)
    juu = sqrt((j*cos(Θ))^2 + (j*sin(Θ))^2)
    jll = sqrt((j*cos(Θ))^2 + (j*sin(Θ))^2)
    
    return jul,jlu,juu,jll
end;

function NNN(j1,Θ1,j2,Θ2,η,γ)
    jul = sqrt((j1*cos(Θ1)+j2*cos(Θ2)-η*cos(γ))^2 + (j1*sin(Θ1)+j2*sin(Θ2)-η*sin(γ))^2)
    jlu = sqrt((j1*cos(Θ1)+j2*cos(Θ2)+η*cos(γ))^2 + (j1*sin(Θ1)+j2*sin(Θ2)+η*sin(γ))^2)
    juu = sqrt((j1*cos(Θ1)+j2*cos(Θ2))^2 + (j1*sin(Θ1)+j2*sin(Θ2))^2)
    jll = sqrt((j1*cos(Θ1)+j2*cos(Θ2))^2 + (j1*sin(Θ1)+j2*sin(Θ2))^2)
    
    return jul,jlu,juu,jll
end;