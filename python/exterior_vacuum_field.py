
import vacuum_field as vacfield
import time as time

def get_B_ext_plasma(xyz_boundary,nfp,B_coils,I_plasma,coarse_factor=[1,1],digits=14):
    ''' 
    
    The total vacuum field vacuum field on the exterior of a toroidal surface is decomposed into two parts:
      $$B_{ext} = B_{coils}+B_{ext,plasma}$$
    Using BIEST, we compute the contribution of the plasma, such that $B_{ext}\dot n = 0$ on the surface and poloidal circulation of
     * $B_{ext}$  equals `I_plasma`, which is taken as the total toroidal current from the plasma. 

    We will choose for now the points given on the boundary as target points for the solution, and then allow to coarsen the boundary grid for the source points, by a given factor. By default, target = source points and the factor is 1.

    We need the boundary shape, given as an array of xyz point positions on one field period in two angles
      $$\vartheta_j=(2\pi j)/N_p, j=0,\dots,N_p-1$$
      $$\zeta_i=(2\pi i)/(N_t N_{FP}), i=0,\dots,N_t-1$$
    
    
    Inputs:
    xyz_boundary : array of xyz point positions on one field periods, shape is (3,N_t,N_p)
    nfp          : number of field periods
    B_coils      : array of xyz components of the coil field, evaluated at xyz_boundary positions.
    I_plasma     : total toroidal current of the plasma, which is poloidal circulation (integral of $B_{ext}$ along $\vartheta$).
    coarse_factor: factor in toroidal/poloidal direction by which the number of source points is reduced, 
                    must be a factor in N_t and N_p, default is [N_t_factor=1,N_p_factor=1].
    digits       : accuracy of the boundary integral method, measured in digits, default is 14
    
    Output:
    B_ext_plasma : array of xyz components of the exterior vacuum field, at xyz_boundary positions
    '''
    assert xyz_boundary.shape[0]==3 , "First dimension of boundary points must be the cartesian coordinates"
    assert B_coils.shape==xyz_boundary.shape , "Coil field must have the same shape as the boundary points"
    N_t_target=xyz_boundary.shape[1]
    N_p_target=xyz_boundary.shape[2]
    # assert that coarse_factor is a factor in N_p and N_t
    assert  N_t_target % coarse_factor[0]==0, "coarse_factor must be a factor in N_t"
    assert  N_p_target % coarse_factor[1]==0, "coarse_factor must be a factor in N_p"
    
    
    N_t_source=N_t_target // coarse_factor[0]
    N_p_source=N_p_target // coarse_factor[1]
    xyz_boundary_source=xyz_boundary[:,::coarse_factor[0],::coarse_factor[1]]

    start_time = time.time()
    evf = vacfield.ext_vacuum_field()  # external vacuum field!! 
    evf.Setup(digits,nfp,N_t_source,N_p_source,xyz_boundary_source.flatten(),N_t_target,N_p_target)
    end_time = time.time()  
    print(f"finished setup in {end_time-start_time} seconds")
    B_coils_dotN = evf.ComputeBdotN(B_coils.flatten())

    # B_ext_plasma is represented using layer potentials as
    # grad(S[sigma]) + curl(S[J]). The surface current J is harmonic surface
    # vector field and sigma is computed by solving a boundary integral
    # equation (BIE) formulation using GMRES. Bplasma, sigma and J are
    # returned.
    B_ext_plasma,sigma,B_Jplasma =evf.ComputeBplasma(B_coils_dotN,I_plasma)
    end_time = time.time()  
    print(f"finished B_ext_plasma, in {end_time-start_time} seconds")
    return B_ext_plasma
