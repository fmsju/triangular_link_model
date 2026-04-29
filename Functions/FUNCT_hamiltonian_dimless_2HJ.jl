## Functions for constructing the components HJ,HP,Hδ,Hλ of the hexagonal Rydberg Hamiltonian as MPOs and two starting MPS for the ground and first excited states
function Hamiltonian(Lx,Ly,δJ,J0,J,jd,Θd,je,Θe,jf,Θf,η,γ,C6)
    a,b,L = Lattice(Lx,Ly)

   	a11ul,a11lu,a11uu,a11ll =  NN(jd,Θd,η,γ) # d
	a12ul,a12lu,a12uu,a12ll =  NN(-je,Θe,η,γ) # -e
	a13ul,a13lu,a13uu,a13ll =  NN(jf,Θf,η,γ) # f
    
	a21ul,a21lu,a21uu,a21ll =  NNN(-je,-(pi-Θe),-jd,-(pi-Θd),η,γ) # d+e
	a22ul,a22lu,a22uu,a22ll =  NNN(jd,Θd,-jf,-(pi-Θf),η,γ) # d-f
	a23ul,a23lu,a23uu,a23ll =  NNN(-jf,-(pi-Θf),-je,-(pi-Θe),η,γ) # f+e for s+d-f
    
	b11ul,b11lu,b11uu,b11ll =  NN(-jd,-(pi-Θd),η,γ) # -d
	b12ul,b12lu,b12uu,b12ll =  NN(je,Θe,η,γ) # e
	b13ul,b13lu,b13uu,b13ll =  NN(-jf,Θf,η,γ) # -f
    
	b21ul,b21lu,b21uu,b21ll =  NNN(-jf,-(pi-Θf),jd,Θd,η,γ) # -f+d
	b22ul,b22lu,b22uu,b22ll =  NNN(jf,Θf,je,Θe,η,γ) # -f-e
	b23ul,b23lu,b23uu,b23ll =  NNN(je,Θe,jd,Θd,η,γ) # e+d for s-f-e
    


    VNNSza = 2*abs(η)^6*(1/abs(a11ul)^6 - 1/abs(a11lu)^6 + 1/abs(a12ul)^6 - 1/abs(a12lu)^6 + 2*(1/abs(a13ul)^6 - 1/abs(a13lu)^6)) # including 1pB SzpA parts
    VNNSzb = 2*abs(η)^6*(1/abs(b11ul)^6 - 1/abs(b11lu)^6 + 1/abs(b12ul)^6 - 1/abs(b12lu)^6 + 2*(1/abs(b13ul)^6 - 1/abs(b13lu)^6))

    os_J0 = OpSum() # J/VNNa_const part
    
    for i in range(0,Ly-1), j in range(0,Lx-1)
        os_J0 += 2*J0,"Sx",a[i*Lx+j+1] # A plaquettes => p
        
        os_J0 += 2*J0,"Sx",b[i*Lx+j+1] # B plaquettes => p+f
    end

    os_J = OpSum() # J/VNNa_const part
    
    for i in range(0,Ly-1), j in range(0,Lx-1)
        os_J += 2*J,"Sx",a[i*Lx+j+1] # A plaquettes => p
        
        os_J += 2*J,"Sx",b[i*Lx+j+1] # B plaquettes => p+f
    end

    os_NN = OpSum()
    
    for i in range(1,Ly-1), j in range(0,Lx-2) # A plaquettes
        os_NN += VNNSza,"Sz",a[i*Lx+j+1] # including Sz*Id for f
        
        os_NN += 2*abs(η)^6* (1/abs(a11lu)^6 - 1/abs(a11ul)^6),"Sz",b[i*Lx+(j+1)+1],"Id",a[i*Lx+j+1] # d
        os_NN += 2*abs(η)^6* (1/abs(a12lu)^6 - 1/abs(a12ul)^6),"Sz",b[(i-1)*Lx+j+1],"Id",a[i*Lx+j+1] # -e
        
        os_NN += 2*abs(η)^6* 2*(2/(abs(a11ll)^6) - 1/abs(a11ul)^6 - 1/abs(a11lu)^6),"Sz",b[i*Lx+(j+1)+1],"Sz",a[i*Lx+j+1] # d
        os_NN += 2*abs(η)^6* 2*(2/(abs(a12ll)^6) - 1/abs(a12ul)^6 - 1/abs(a12lu)^6),"Sz",b[(i-1)*Lx+j+1],"Sz",a[i*Lx+j+1] # -e
        os_NN += 2*abs(η)^6* 2*(2/(abs(a13ll)^6) - 1/abs(a13ul)^6 - 1/abs(a13lu)^6),"Sz",b[i*Lx+j+1],"Sz",a[i*Lx+j+1] # f
    end
    
    #for i=0, j in range(0,Lx-2) 
    #    os_NN += VNNSza - 2*abs(η)^6*(1/abs(a12ul)^6 - 1/abs(a12lu)^6),"Sz",a[i*Lx+j+1] # including Sz*Id for f ; minus -e
    #    
    #    os_NN += 2*abs(η)^6* (1/abs(a11lu)^6 - 1/abs(a11ul)^6),"Sz",b[i*Lx+(j+1)+1],"Id",a[i*Lx+j+1] # d
    #    
    #    os_NN += 2*abs(η)^6* 2*(2/(abs(a11ll)^6) - 1/abs(a11ul)^6 - 1/abs(a11lu)^6),"Sz",b[i*Lx+(j+1)+1],"Sz",a[i*Lx+j+1] # d
    #    os_NN += 2*abs(η)^6* 2*(2/(abs(a13ll)^6) - 1/abs(a13ul)^6 - 1/abs(a13lu)^6),"Sz",b[i*Lx+j+1],"Sz",a[i*Lx+j+1] # f
    #end
    
    #for i in range(1,Ly-1), j=Lx-1
    #    os_NN += VNNSza - 2*abs(η)^6*(1/abs(a11ul)^6 - 1/abs(a11lu)^6),"Sz",a[i*Lx+j+1] # including Sz*Id for f
        
    #    os_NN += 2*abs(η)^6* (1/abs(a12lu)^6 - 1/abs(a12ul)^6),"Sz",b[(i-1)*Lx+j+1],"Id",a[i*Lx+j+1] # -e
        
    #    os_NN += 2*abs(η)^6* 2*(2/(abs(a12ll)^6) - 1/abs(a12ul)^6 - 1/abs(a12lu)^6),"Sz",b[(i-1)*Lx+j+1],"Sz",a[i*Lx+j+1] # -e
    #    os_NN += 2*abs(η)^6* 2*(2/(abs(a13ll)^6) - 1/abs(a13ul)^6 - 1/abs(a13lu)^6),"Sz",b[i*Lx+j+1],"Sz",a[i*Lx+j+1] # f
    #end
    
    #for i=0, j = Lx-1
    #    os_NN += VNNSza - 2*abs(η)^6*(1/abs(a11ul)^6 - 1/abs(a11lu)^6 + 1/abs(a12ul)^6 - 1/abs(a12lu)^6),"Sz",a[i*Lx+j+1] # including Sz*Id for f

    #    os_NN += 2*abs(η)^6* 2*(2/(abs(a13ll)^6) - 1/abs(a13ul)^6 - 1/abs(a13lu)^6),"Sz",b[i*Lx+j+1],"Sz",a[i*Lx+j+1] # f
    #end
    
    for i in range(0,Ly-2), j in range(1,Lx-1) # B plaquettes
        os_NN += VNNSzb,"Sz",b[i*Lx+j+1] # including Sz*Id for f

        os_NN += 2*abs(η)^6* (1/abs(b11lu)^6 - 1/abs(b11ul)^6),"Sz",a[i*Lx+(j-1)+1],"Id",b[i*Lx+j+1] # -d
        os_NN += 2*abs(η)^6* (1/abs(b12lu)^6 - 1/abs(b12ul)^6),"Sz",a[(i+1)*Lx+j+1],"Id",b[i*Lx+j+1] # e
        
        os_NN += 2*abs(η)^6* 2*(2/(abs(b11ll)^6) - 1/abs(b11ul)^6 - 1/abs(b11lu)^6),"Sz",a[i*Lx+(j-1)+1],"Sz",b[i*Lx+j+1] # -d
        os_NN += 2*abs(η)^6* 2*(2/(abs(b12ll)^6) - 1/abs(b12ul)^6 - 1/abs(b12lu)^6),"Sz",a[(i+1)*Lx+j+1],"Sz",b[i*Lx+j+1] # e
        os_NN += 2*abs(η)^6* 2*(2/(abs(b13ll)^6) - 1/abs(b13ul)^6 - 1/abs(b13lu)^6),"Sz",a[i*Lx+j+1],"Sz",b[i*Lx+j+1] # -f
    end
    
    #for i=Ly-1, j in range(1,Lx-1) 
    #    os_NN += VNNSzb - 2*abs(η)^6*(1/abs(b12ul)^6 - 1/abs(b12lu)^6),"Sz",b[i*Lx+j+1] # including Sz*Id for f

    #    os_NN += 2*abs(η)^6* (1/abs(b11lu)^6 - 1/abs(b11ul)^6),"Sz",a[i*Lx+(j-1)+1],"Id",b[i*Lx+j+1] # -d
        
    #    os_NN += 2*abs(η)^6* 2*(2/(abs(b11ll)^6) - 1/abs(b11ul)^6 - 1/abs(b11lu)^6),"Sz",a[i*Lx+(j-1)+1],"Sz",b[i*Lx+j+1] # -d
    #    os_NN += 2*abs(η)^6* 2*(2/(abs(b13ll)^6) - 1/abs(b13ul)^6 - 1/abs(b13lu)^6),"Sz",a[i*Lx+j+1],"Sz",b[i*Lx+j+1] # -f
    #end
    
    #for i in range(0,Ly-2), j=0
    #    os_NN += VNNSzb - 2*abs(η)^6*(1/abs(b11ul)^6 - 1/abs(b11lu)^6),"Sz",b[i*Lx+j+1] # including Sz*Id for f

    #    os_NN += 2*abs(η)^6* (1/abs(b12lu)^6 - 1/abs(b12ul)^6),"Sz",a[(i+1)*Lx+j+1],"Id",b[i*Lx+j+1] # e
        
    #    os_NN += 2*abs(η)^6* 2*(2/(abs(b12ll)^6) - 1/abs(b12ul)^6 - 1/abs(b12lu)^6),"Sz",a[(i+1)*Lx+j+1],"Sz",b[i*Lx+j+1] # e
    #    os_NN += 2*abs(η)^6* 2*(2/(abs(b13ll)^6) - 1/abs(b13ul)^6 - 1/abs(b13lu)^6),"Sz",a[i*Lx+j+1],"Sz",b[i*Lx+j+1] # -f
    #end
    
    #for i=Ly-1 , j=0
    #    os_NN += VNNSzb - 2*abs(η)^6*(1/abs(b11ul)^6 - 1/abs(b11lu)^6 + 1/abs(b12ul)^6 - 1/abs(b12lu)^6),"Sz",b[i*Lx+j+1] # including Sz*Id for f
        
    #    os_NN += 2*abs(η)^6* 2*(2/(abs(b13ll)^6) - 1/abs(b13ul)^6 - 1/abs(b13lu)^6),"Sz",a[i*Lx+j+1],"Sz",b[i*Lx+j+1] # -f
    #end
    
    
    os_δ = OpSum() # =δ/VNNa_const to J
    
    for i in range(0,Ly-1), j in range(0,Lx-1) 
        os_δ += δJ,"Sz",a[i*Lx+j+1] # A plaquettes
        
        os_δ += δJ,"Sz",b[i*Lx+j+1] # B plaquettes
    end

    
    os_La = OpSum() # lambda operator from NNN
    
    for i in range(1,Ly-1), j in range(0,Lx-2) # A plaquettes
	os_La += 2*abs(η)^6/2*(-1/abs(a21ul)^6 + 1/abs(a21lu)^6),"Id",b[i*Lx+j+1],"Sz",b[i*Lx+(j+1)+1] # -f+d
	os_La += 2*abs(η)^6/2*(1/abs(a21ul)^6 - 1/abs(a21lu)^6),"Sz",b[i*Lx+j+1],"Id",b[i*Lx+(j+1)+1] # -f+d
	
	os_La += 2*abs(η)^6/2*(-1/abs(a22ul)^6 + 1/abs(a22lu)^6),"Id",b[i*Lx+j+1],"Sz",b[(i-1)*Lx+j+1] # -f-e
	os_La += 2*abs(η)^6/2*(1/abs(a22ul)^6 - 1/abs(a22lu)^6),"Sz",b[i*Lx+j+1],"Id",b[(i-1)*Lx+j+1] # -f-e
	
	os_La += 2*abs(η)^6/2*(-1/abs(a23ul)^6 + 1/abs(a23lu)^6),"Sz",b[(i-1)*Lx+j+1],"Id",b[i*Lx+(j+1)+1] # e+d for s-f-e
	os_La += 2*abs(η)^6/2*(1/abs(a23ul)^6 - 1/abs(a23lu)^6),"Id",b[(i-1)*Lx+j+1],"Sz",b[i*Lx+(j+1)+1] # e+d for s-f-e
	
        os_La += 2*abs(η)^6*(-1/abs(a21ul)^6 - 1/abs(a21lu)^6 + 1/abs(a21uu)^6 + 1/abs(a21ll)^6),"Sz",b[i*Lx+j+1],"Sz",b[i*Lx+(j+1)+1] # -f+d
        os_La += 2*abs(η)^6*(-1/abs(a22ul)^6 - 1/abs(a22lu)^6 + 1/abs(a22uu)^6 + 1/abs(a22ll)^6),"Sz",b[i*Lx+j+1],"Sz",b[(i-1)*Lx+j+1] # -f-e
        os_La += 2*abs(η)^6*(-1/abs(a23ul)^6 - 1/abs(a23lu)^6 + 1/abs(a23uu)^6 + 1/abs(a23ll)^6),"Sz",b[(i-1)*Lx+j+1],"Sz",b[i*Lx+(j+1)+1] # e+d for s-f-e
    end
    
    #for i=0, j in range(0,Lx-2)
#	os_La += 2*abs(η)^6/2*(-1/abs(b21ul)^6 + 1/abs(b21lu)^6),"Id",b[i*Lx+j+1],"Sz",b[i*Lx+(j+1)+1] # -f+d
#	os_La += 2*abs(η)^6/2*(1/abs(b21ul)^6 - 1/abs(b21lu)^6),"Sz",b[i*Lx+j+1],"Id",b[i*Lx+(j+1)+1] # -f+d
	
    #    os_La += 2*abs(η)^6*(-1/abs(b21ul)^6 - 1/abs(b21lu)^6 + 1/abs(b21uu)^6 + 1/abs(b21ll)^6),"Sz",b[i*Lx+j+1],"Sz",b[i*Lx+(j+1)+1] # -f+d
    #end
    
    #for i in range(1,Ly-1), j=Lx-1
#	os_La += 2*abs(η)^6/2*(-1/abs(b21ul)^6 + 1/abs(b21lu)^6),"Id",b[i*Lx+j+1],"Sz",b[(i-1)*Lx+j+1] # -f-e
#	os_La += 2*abs(η)^6/2*(1/abs(b21ul)^6 - 1/abs(b21lu)^6),"Sz",b[i*Lx+j+1],"Id",b[(i-1)*Lx+j+1] # -f-e

    #    os_La += 2*abs(η)^6*(-1/abs(b22ul)^6 - 1/abs(b22lu)^6 + 1/abs(b22uu)^6 + 1/abs(b22ll)^6),"Sz",b[i*Lx+j+1],"Sz",b[(i-1)*Lx+j+1] # -f-e
    #end
    
    for i in range(0,Ly-2), j in range(1,Lx-1) # B plaquettes
	os_La += 2*abs(η)^6/2*(-1/abs(b21ul)^6 + 1/abs(b21lu)^6),"Id",a[i*Lx+(j-1)+1],"Sz",a[(i+1)*Lx+j+1] # d+e
	os_La += 2*abs(η)^6/2*(1/abs(b21ul)^6 - 1/abs(b21lu)^6),"Sz",a[i*Lx+(j-1)+1],"Id",a[(i+1)*Lx+j+1] # d+e
	
	os_La += 2*abs(η)^6/2*(1/abs(b22ul)^6 - 1/abs(b22lu)^6),"Id",a[i*Lx+(j-1)+1],"Sz",a[i*Lx+j+1] # d-f
	os_La += 2*abs(η)^6/2*(-1/abs(b22ul)^6 + 1/abs(b22lu)^6),"Sz",a[i*Lx+(j-1)+1],"Id",a[i*Lx+j+1] # d-f
	
	os_La += 2*abs(η)^6/2*(-1/abs(b23ul)^6 + 1/abs(b23lu)^6),"Id",a[i*Lx+j+1],"Sz",a[(i+1)*Lx+j+1] # f+e for s+d-f
	os_La += 2*abs(η)^6/2*(1/abs(b23ul)^6 - 1/abs(b23lu)^6),"Sz",a[i*Lx+j+1],"Id",a[(i+1)*Lx+j+1] # f+e for s+d-f
	
        os_La += 2*abs(η)^6*(-1/abs(b21ul)^6 - 1/abs(b21lu)^6 + 1/abs(b21uu)^6 + 1/abs(b21ll)^6),"Sz",a[i*Lx+(j-1)+1],"Sz",a[(i+1)*Lx+j+1] # d+e
        os_La += 2*abs(η)^6*(-1/abs(b22ul)^6 - 1/abs(b22lu)^6 + 1/abs(b22uu)^6 + 1/abs(b22ll)^6),"Sz",a[i*Lx+(j-1)+1],"Sz",a[i*Lx+j+1] # d-f
        os_La += 2*abs(η)^6*(-1/abs(b23ul)^6 - 1/abs(b23lu)^6 + 1/abs(b23uu)^6 + 1/abs(b23ll)^6),"Sz",a[i*Lx+j+1],"Sz",a[(i+1)*Lx+j+1] # f+e for s+d-f
    end
    
    #for i=Ly-1, j in range(1,Lx-1)
#	os_La += 2*abs(η)^6/2*(1/abs(b21ul)^6 - 1/abs(b21lu)^6),"Id",a[i*Lx+(j-1)+1],"Sz",a[i*Lx+j+1] # d-f
#	os_La += 2*abs(η)^6/2*(-1/abs(b21ul)^6 + 1/abs(b21lu)^6),"Sz",a[i*Lx+(j-1)+1],"Id",a[i*Lx+j+1] # d-f

    #    os_La += 2*abs(η)^6*(-1/abs(b22ul)^6 - 1/abs(b22lu)^6 + 1/abs(b22uu)^6 + 1/abs(b22ll)^6),"Sz",a[i*Lx+(j-1)+1],"Sz",a[i*Lx+j+1] # d-f
    #end
    
    #for i in range(0,Ly-2), j=0
#	os_La += 2*abs(η)^6/2*(-1/abs(b21ul)^6 + 1/abs(b21lu)^6),"Id",a[i*Lx+j+1],"Sz",a[(i+1)*Lx+j+1] # f+e for s+d-f
#	os_La += 2*abs(η)^6/2*(1/abs(b21ul)^6 - 1/abs(b21lu)^6),"Sz",a[i*Lx+j+1],"Id",a[(i+1)*Lx+j+1] # f+e for s+d-f

    #    os_La += 2*abs(η)^6*(-1/abs(b23ul)^6 - 1/abs(b23lu)^6 + 1/abs(b23uu)^6 + 1/abs(b23ll)^6),"Sz",a[i*Lx+j+1],"Sz",a[(i+1)*Lx+j+1] # f+e for s+d-f	
    #end

    sites = siteinds("S=1/2",L);

    return MPO(os_J0,sites),MPO(os_J,sites),MPO(os_NN,sites),MPO(os_δ,sites),MPO(os_La,sites),randomMPS(sites,10),randomMPS(sites,10),L;
end;