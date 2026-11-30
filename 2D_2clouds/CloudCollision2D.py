import numpy as np
import matplotlib.pyplot as plt

# -----------------------------
# Param
# -----------------------------
gamma=1.4
R=1.0
domain_x=(0.0,10.0)
domain_y=(0.0,5.0)
nx=200
ny=200
cfl=0.3
tend=2.0
#----------------------------
# Grid setup
#----------------------------
def create_grid(nx, ny, domain_x, domain_y):
    dx = (domain_x[1] - domain_x[0]) / (nx - 2)
    dy = (domain_y[1] - domain_y[0]) / (ny - 2)
    x = domain_x[0] + (np.arange(nx) - 0.5) * dx
    y = domain_y[0] + (np.arange(ny) - 0.5) * dy
    X, Y = np.meshgrid(x, y)
    return X, Y, dx, dy
#------------------------------
# Initial condition
#------------------------------
def apply_cloud(X,Y,rho_ext,p_ext,u_ext,v_ext,center,radius,cloud_rho,cloud_p,cloud_u,cloud_v):
    cx,cy=center
    mask=(X-cx)**2+(Y-cy)**2<=radius**2
    rho_ext[mask]=cloud_rho
    p_ext[mask]=cloud_p
    u_ext[mask]=cloud_u
    v_ext[mask]=cloud_v
    return rho_ext,p_ext,u_ext,v_ext

def initial_cond(X,Y):
    # ambient
    rho_ext=np.ones_like(X)*0.01
    p_ext=np.ones_like(X)*0.01
    u_ext=np.zeros_like(X)
    v_ext=np.zeros_like(X)
    # center and radius
    radius_C=1.0
    center_left=[2.5,2.5]
    center_right=[7.5,2.5]
    # initial condition for left cloud
    cloud_rho_left=1.0
    cloud_p_left=1.0
    cloud_u_left=1.0
    cloud_v_left=0.0
    rho_ext,p_ext,u_ext,v_ext=apply_cloud(X,Y,rho_ext,p_ext,u_ext,v_ext,center_left,radius_C,cloud_rho_left,cloud_p_left,cloud_u_left,cloud_v_left)
    # initial condition for right cloud
    cloud_rho_right=0.125
    cloud_p_right=0.1
    cloud_u_right=-1.0
    cloud_v_right=0.0
    rho_ext,p_ext,u_ext,v_ext=apply_cloud(X,Y,rho_ext,p_ext,u_ext,v_ext,center_right,radius_C,cloud_rho_right,cloud_p_right,cloud_u_right,cloud_v_right)
    # conservative quantities
    E=p_ext/(gamma-1.0)+(rho_ext*(u_ext**2+v_ext**2))/2
    U=np.zeros((4,X.shape[0],X.shape[1]))
    U[0,:,:]=rho_ext
    U[1,:,:]=rho_ext*u_ext
    U[2,:,:]=rho_ext*v_ext
    U[3,:,:]=E
    return U
#-------------------------
# Boundary condition
#--------------------------
def apply_BC(U):
    """Apply periodic boundaries by wrapping opposite physical edges."""
    U[:,0,:]=U[:,-2,:]
    U[:,-1,:]=U[:,1,:]
    U[:,:,0]=U[:,:,-2]
    U[:,:,-1]=U[:,:,1]
    return U
def apply_BC_outflow(U):
    """Apply zero gradient outflow boundary conditions. 
    U has shape (nvar,ny,nx) with one ghost-cell layer"""
    # copy the nearst cells into left and right ghost cells
    U[:,:,0]=U[:,:,1]
    U[:,:,-1]=U[:,:,-2]
    # copy nearest cells into bottom and top ghost cells
    U[:,0,:]=U[:,1,:]
    U[:,-1,:]=U[:,-2,:]
    return U
#-----------------------
# 2D CFL
#-----------------------
def twoD_dt(U,delta_x,delta_y,GAMMA,CFLv,c_x=None,c_y=None):
    rho=np.maximum(U[0],1e-12)
    u=U[1]/rho
    v=U[2]/rho
    p=(GAMMA-1.0)*(U[3]-0.5*rho*(u**2+v**2))
    p=np.maximum(p,1e-12)
    rho=np.maximum(rho,1e-12)
    c=np.sqrt(GAMMA*p/rho)
    max_speed_x=np.max(np.abs(u)+c)
    max_speed_y=np.max(np.abs(v)+c)
    dt_x=delta_x/(max_speed_x+1e-12)
    dt_y=delta_y/(max_speed_y+1e-12)
    return CFLv*min(dt_x,dt_y)
#----------------------------
# W=[rho,u,v,p] Primitive Variables; U=[rho, rho*u, rho*v, E] conservative Variables
#----------------------------
RHO_FLOOR=1e-12
P_FLOOR=1e-12
def cons_to_prim(U,GAMMA,rho_floor=RHO_FLOOR, p_floor=P_FLOOR):
    rho=np.maximum(U[0],rho_floor)
    u=U[1]/rho
    v=U[2]/rho
    p_raw=(GAMMA-1.0)*(U[3]-0.5*rho*(u**2+v**2))
    p=np.maximum(p_raw,p_floor)

    W=np.zeros_like(U)
    W[0]=rho
    W[1]=u
    W[2]=v
    W[3]=p
    return W

def prim_to_cons(W,GAMMA):
    """Convert primitive [rho, u, v, p] states to conservative states."""
    rho,u,v,p=W
    U=np.empty_like(W)
    U[0]=rho
    U[1]=rho*u
    U[2]=rho*v
    U[3]=p/(GAMMA-1.0)+0.5*rho*(u**2+v**2)
    return U
# -----------------------------
# Slope limiter (minmod)
# -----------------------------
def minmod(a, b):
    return np.where(a*b > 0, np.sign(a)*np.minimum(np.abs(a), np.abs(b)), 0.0)
#----------------------
# reconstruct
#----------------------
def reconstruct(W,axis,periodic=True):
    nvar,num_y,num_x=W.shape
    WL=np.zeros_like(W)
    WR=np.zeros_like(W)
    for v_index in range(nvar):
        if axis ==1:
            dL=W[v_index,:,:]-np.roll(W[v_index,:,:],1,axis=1)
            dR=np.roll(W[v_index,:,:],-1,axis=1)-W[v_index,:,:]
            slope_axis=0
        else:
            dL=W[v_index,:,:]-np.roll(W[v_index,:,:],1,axis=0)
            dR=np.roll(W[v_index,:,:],-1,axis=0)-W[v_index,:,:]
            slope_axis=1
        slope=minmod(dL,dR)
        if not periodic:
            # Set the slopes in the ghost cells to zero
            if slope_axis==0:
                slope[0,:]=0
                slope[-1,:]=0
            else:
                slope[:,0]=0
                slope[:,-1]=0
        WL[v_index,:,:]=W[v_index,:,:]-0.5*slope
        WR[v_index,:,:]=W[v_index,:,:]+0.5*slope
    return WL,WR
#---------------------
# flux calculation
#--------------------
def get_flux(U,GAMMA,dirc):
    W=cons_to_prim(U,GAMMA)
    rho,u,v,p=W
    E=p/(GAMMA-1.0)+(rho*(u**2+v**2))/2
    Flux=np.zeros_like(W)
    if dirc ==0:
        Flux[0]=rho*u
        Flux[1]=rho*u**2+p
        Flux[2]=rho*u*v
        Flux[3]=u*(E+p)
    else:
        Flux[0]=rho*v
        Flux[1]=rho*u*v
        Flux[2]=rho*v**2+p
        Flux[3]=v*(E+p)
    return W,Flux
#--------------------
# sound speed
#--------------------
def get_sound_speed(W, GAMMA):
    rho,u,v,p=W
    return np.sqrt(GAMMA * np.maximum(p, 1e-12) / np.maximum(rho, 1e-12))
#--------------------
# HLL
#--------------------
def hll_flux(UL, UR,GAMMA,dirc):
    # UL/UR are conservative states. Keep them intact for the HLL jump term.
    UL_cons = UL
    UR_cons = UR
    WL,FL = get_flux(UL_cons, GAMMA, dirc)
    WR,FR = get_flux(UR_cons, GAMMA, dirc)
    cL=get_sound_speed(WL,GAMMA)
    cR=get_sound_speed(WR,GAMMA)
    if dirc == 0:
        velL, velR = WL[1], WR[1]
        SL = np.minimum(velL - cL, velR - cR)
        SR = np.maximum(velL + cL, velR + cR)
    elif dirc == 1:       
        vL, vR = WL[2], WR[2]
        SL = np.minimum(vL - cL, vR - cR)
        SR = np.maximum(vL + cL, vR + cR)
    else:
        raise ValueError("dirc must be 0 (x) or 1 (y)")
    F_hll = np.zeros_like(FL)
    denom = np.maximum(SR - SL, 1e-12)
    for i in range(4):
        F_center = (SR*FL[i]- SL*FR[i] + SL*SR*(UR_cons[i] - UL_cons[i])) / denom
        F_hll[i]=np.where(SL >= 0, FL[i], 
                   np.where(SR <= 0, FR[i], F_center))
    return F_hll
#-----------------
#Hllc
#-----------------
def hllc_flux(UL,UR,GAMMA,dirc):
    WL,FL = get_flux(UL, GAMMA, dirc)
    WR,FR = get_flux(UR, GAMMA, dirc)
    rhoL,uL, vL, pL = WL
    rhoR,uR,vR,pR=WR
    # Normal and tangential velocities
    if dirc == 0:
        vnL, vnR = uL, uR
    elif dirc == 1:
        vnL, vnR = vL, vR
    else:
        raise ValueError("dirc must be 0 (x) or 1 (y)")
    cL, cR = get_sound_speed(WL, GAMMA), get_sound_speed(WR, GAMMA)
    # Left and right wave speeds
    SL = np.minimum(vnL-cL, vnR-cR)
    SR = np.maximum(vnL+cL, vnR+cR)
    # Contact wave speed
    tiny=1e-12
    den=rhoL*(SL-vnL)-rhoR*(SR-vnR)
    den=np.where(np.abs(den)>tiny,den,tiny)
    SM = (pR-pL+ rhoL*vnL*(SL-vnL)- rhoR*vnR*(SR-vnR))/den
    # Star region densities
    rho_ML= rhoL*(SL-vnL)/np.where(np.abs(SL-SM)>tiny,SL-SM,tiny)
    rho_MR = rhoR*(SR-vnR)/np.where(np.abs(SR-SM)>tiny,SR-SM,tiny)
    p_ML = pL + rhoL * (SL-vnL) * (SM-vnL)
    p_MR = pR + rhoR * (SR-vnR) * (SM-vnR)
    # dirc
    if dirc == 0:
        u_starL, v_starL = SM, vL
        u_starR, v_starR = SM, vR
    elif dirc == 1:
        u_starL, v_starL = uL, SM
        u_starR, v_starR = uR, SM
    else:
        raise ValueError("dirc must be 0 (x) or 1 (y)")
    # Star region energies
    EL,ER= UL[3],UR[3]
    E_starL = ((SL-vnL)*EL-pL*vnL+p_ML*SM)/np.where(np.abs(SL-SM)>tiny, SL-SM, -tiny)
    E_starR = ((SR-vnR)*ER-pR*vnR+p_MR*SM) /np.where(np.abs(SR-SM)>tiny, SR-SM, tiny)
    # Star region conservative states
    U_starL = np.array([rho_ML,rho_ML*u_starL,rho_ML*v_starL,E_starL])
    U_starR = np.array([rho_MR,rho_MR*u_starR,rho_MR*v_starR,E_starR])
    # Star region fluxes
    F_starL = FL + SL*(U_starL-UL)
    F_starR = FR + SR*(U_starR-UR)
    F_hllc = np.zeros_like(FL)
    for i in range(4):
        F_hllc[i] = np.where(SL >= 0, FL[i],
                            np.where(SR <= 0, FR[i],np.where(SM >= 0, F_starL[i], F_starR[i])))
    return F_hllc
#------------------
# get godunov update 
#------------------
def get_godunov_update(U,dx,dy,Gamma,bc_func=apply_BC):
    periodic=(bc_func==apply_BC)
    W=cons_to_prim(U,Gamma)
    # x direction
    WLx,WRx=reconstruct(W,axis=2,periodic=periodic)
    Fx=hll_flux(prim_to_cons(WRx,Gamma),prim_to_cons(np.roll(WLx,-1,axis=2), Gamma),Gamma, dirc=0)
    # y direction
    WLy,WRy=reconstruct(W,axis=1,periodic=periodic)
    Fy = hll_flux(prim_to_cons(WRy,Gamma),prim_to_cons(np.roll(WLy,-1,axis=1),Gamma),Gamma, dirc=1)
    div_Fx=(Fx[:,1:-1,1:-1]-Fx[:,1:-1,:-2])/dx
    div_Fy=(Fy[:,1:-1,1:-1]-Fy[:,:-2,1:-1])/dy
    # 
    L_U = np.zeros_like(U)
    L_U = np.zeros_like(U)
    L_U[:,1:-1,1:-1] = -div_Fx - div_Fy
    # print("U:", U.shape)
    # print("Fx:", Fx.shape)
    # print("Fy:", Fy.shape)
    # print("div_Fx:", div_Fx.shape)
    # print("div_Fy:", div_Fy.shape)
    # print("L_U interior:", L_U[:, 1:-1, 1:-1].shape)
    return L_U
#------------------
# advance
#-----------------
def advance(U, dt, dx, dy, Gamma,bc_func=apply_BC):
    # predict
    L_U0 = get_godunov_update(U, dx, dy, Gamma, bc_func=bc_func) 
    U1 = U + dt*L_U0
    U1 = bc_func(U1)
    # correct
    L_U1 = get_godunov_update(U1, dx, dy, Gamma, bc_func=bc_func)
    U_new = 0.5*U+0.5*(U1 + dt*L_U1)
    U_new = bc_func(U_new)
    return U_new    
#---------------
# step
#--------------
def step(state, dt, dx, dy, Gamma,bc_func=apply_BC):
    U = state['U']
    t = state['t']
    U_new = advance(U,dt,dx,dy,Gamma,bc_func=bc_func)
    U_new = bc_func(U_new)
    state['U'] = U_new
    state['t'] = t + dt
    return state    
#----------------------
# main
#----------------------
# if __name__ == "__main__":
#     X, Y, dx, dy = create_grid(nx, ny, domain_x, domain_y)
#     U = initial_cond(X, Y)
#     plt.ion()
#     fig, ax = plt.subplots(figsize=(10, 5))
#     t = 0.0
#     step = 0
#     print('begin')


# finally one rhs[:,1:-1,1:-1]=-
