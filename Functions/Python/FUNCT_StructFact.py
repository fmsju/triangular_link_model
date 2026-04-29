#Observables

import math
import cmath



def hexcoord(Lx,Ly):
	hexco = []
	d_plt = 1
	e_plt = 0.7
	Thet_d = math.pi/6
	Thet_e = math.pi/2
	for i in range(0,Ly):
    		for j in range(0,Lx):
        		point_A = [Ly/2 * 2*d_plt*math.cos(Thet_d) + j*2*d_plt*math.cos(Thet_d) -i*(d_plt*math.cos(Thet_d)+e_plt*math.cos(Thet_e)),i*(d_plt*math.sin(Thet_d)+e_plt*math.sin(Thet_e))]
        		point_B = [Ly/2 * 2*d_plt*math.cos(Thet_d)-d_plt*math.cos(Thet_d) + j*2*d_plt*math.cos(Thet_d) - i*d_plt*math.cos(Thet_d), d_plt*math.sin(Thet_d)+i*(d_plt*math.sin(Thet_d)+e_plt*math.sin(Thet_e))]
        		hexco.append(point_A)
        		hexco.append(point_B)
	return hexco

def Structf_z(S,L,kx,ky):
    S_z = []
    for i in range(0,len(J)):
        S_z_i = 0
        for j in range(0,L): # ri from SiSj
            for p in range(0,L): # rj 
                S_z_i = S_z_i + (cmath.exp(complex(0,(hexco[j][0]-hexco[p][0])*kx+(hexco[j][1]-hexco[p][1])*ky)) * S[i][j][p])
        S_z.append((1/L**2)*S_z_i.real)
    return S_z


def Structf_x(S,L,kx,ky):
    S_x = []
    for i in range(0,len(J)):
        S_x_i = 0
        for j in range(0,L): # ri from SiSj
            for p in range(0,L): # rj 
                S_x_i = S_x_i + (cmath.exp(complex(0,(hexco[j][0]-hexco[p][0])*kx+(hexco[j][1]-hexco[p][1])*ky)) * S[i][j][p])
        S_x.append((1/L**2)*S_x_i.real)
    return S_x