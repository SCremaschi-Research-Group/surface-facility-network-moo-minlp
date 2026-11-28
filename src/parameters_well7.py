from pyomo.environ import *

def load_parameters2(model,data):
   
    # ----------------------------------------------------------------------
    # Fluid properties
    # ----------------------------------------------------------------------

    rho = {}
    mu = {}

    for f in model.nf:
        if f == 1: #Oil
            rho[f] = 840  # 780 #840 #844 #density (kg/m**3)
            mu[f] =  10.88*1.5 #2.49 #10.88 #40.51 #viscosity (cp) 
        if f == 2: #water
            rho[f] = 1000
            mu[f] = 1
        if f == 3: #gas
            rho[f] = 10
            mu[f] = 0.01

    # ----------------------------------------------------------------------
    # Solid properties
    # ----------------------------------------------------------------------

    Dp = {}
    v_dp = {}

    for p in model.np:

        # ----------------------------------------------------------------------
        # Solid particle diameter
        # ----------------------------------------------------------------------

        if p == 1:
            Dp[p] = 25  # in micron  
        if p == 2:
            Dp[p] = 50
        if p == 3:
            Dp[p] = 50   
        if p == 4:
            Dp[p] = 100 
        
        for f in model.nf:
            if f <= 2:
                v_dp[p,f] = (2650 - rho[f]) *9.81 * (Dp[p]* 10 ** -6) ** 2 / 18 / (mu[f] * 10 ** -3) * 60# m/s 
            else:
                v_dp[p,f] = 1

    v_g = 0.07 * ((rho[1] - rho[3]) / rho[3]) ** 0.5

    model.rho_s = Param(initialize = 2650) 
    model.rho_f = Param(model.nf,initialize = rho) 
    model.mu_f = Param(model.nf,initialize = mu) 
    model.dp = Param(model.np, initialize = Dp)
    model.v_dp = Param(model.np, model.nf, initialize = v_dp)
    model.v_g = Param(initialize = v_g)

    GLR = 0.05/0.95


    # ----------------------------------------------------------------------
    # Well properties
    # ----------------------------------------------------------------------

    Q = {}
    WC = {}


    Mp = {}
    Mp_Dp = {}
    vol_frac = {}

    GLR = {}

    d50_low = {}
    d50_up = {}

    d2_low = {}
    d2_up = {}

    d98_low = {}
    d98_up = {}

    dp_avg_low = {}
    dp_avg_up = {}

    

    for l in model.nl:
        

        for f in model.nf:
            if l ==2:
                d50_low[f,l] = 1
                d50_up[f,l] = 9

                d2_low[f,l] = 1
                d2_up[f,l] = 10000

                d98_low[f,l] = 1
                d98_up[f,l] = 10000

            elif l == 3 or l==1:
                d50_low[f,l] = 1
                d50_up[f,l] = 250

                d2_low[f,l] = 0.18 * d50_low[f,l]
                d2_up[f,l] = 0.18 * d50_up[f,l]

                d98_low[f,l] = 1.97 * d50_low[f,l]
                d98_up[f,l] = 1.97 * d50_up[f,l]

            if f == 3:
                d50_low[f,l] = 1 #NA
                d50_up[f,l] = 1

                d2_low[f,l] = 1
                d2_up[f,l] = 1

                d98_low[f,l] = 1
                d98_up[f,l] = 1


    for w in model.nw:  

        # ----------------------------------------------------------------------
        # Production flow rate, water cut, Gas-liquid ratio, and sand rate
        # ----------------------------------------------------------------------

        GLR_c = 0.05
        WC2 = (1-GLR_c)/2 #=c0.1
        vol_frac_min = 50
        vol_frac_max = 50
        if w == 1: # Well 1
            
            WC[w] = WC2  # Water cut (m**3/m**3) 
            GLR[w] =GLR_c  # Gas-liquid ratio (m**3/m**3)
            Q[w] = data['dp']/2   # 690166 / 2   # Liquid volumetric flow rate (BPD)

            Mp[w] = 50 * 10**-6 * 10 ** 3# Sand vol frac (ppm to vol frac) #Conv factor added for thousand barrel to BPD conversion
                                                                                                
            Mp_Dp[1] = 1
            Mp_Dp[2] = 0
            Mp_Dp[3] = 0          
            Mp_Dp[4] = 0

        if w >= 2: 
            WC[w] = WC2  # Water cut (m**3/m**3) 
            GLR[w] =GLR_c  # Gas-liquid ratio (m**3/m**3)
            Q[w] = data['dp']/2   # 690166 / 2   # Liquid volumetric flow rate (BPD)

            Mp[w] = 50 * 10**-6 * 10 ** 3# Sand vol frac (ppm to vol frac) #Conv factor added for thousand barrel to BPD conversion

            Mp_Dp[1] = 0     
            Mp_Dp[2] = 1     
            Mp_Dp[3] = 0          
            Mp_Dp[4] = 0

        for f in model.nf:
            for p in model.np:
                if f == 1:
                    vol_frac[p,f,w] = Mp[w] * Mp_Dp[p] * (1-WC[w]- GLR[w]) #*(1 - GLR[w]) 
                if f == 2:
                    vol_frac[p,f,w] = Mp[w] * Mp_Dp[p] * (WC[w])
                if f == 3:
                    vol_frac[p,f,w] = 0
    

        for l in model.nl:
            dp_avg_low[l] = min(Dp[p] for p in model.np)
            dp_avg_up[l] = max(Dp[p] for p in model.np)
        

    model.rho = Param(model.nf, initialize=rho)
    model.mu = Param(model.nf, initialize=mu)
    model.Q = Param(model.nw, initialize = Q) 

    model.WC= Param(model.nw, initialize = WC)
    model.GLR= Param(model.nw, initialize = GLR)

    model.vol_frac_min= Param(initialize = vol_frac_min)
    model.vol_frac_max= Param(initialize = vol_frac_max)

    model.vol_frac= Param(model.np, model.nf, model.nw, initialize = vol_frac)

    model.d50_low = Param(model.nf, model.nl, initialize = d50_low) 
    model.d50_up = Param(model.nf, model.nl, initialize = d50_up) 

    model.d2_low = Param(model.nf, model.nl, initialize = d2_low) 
    model.d2_up = Param(model.nf, model.nl, initialize = d2_up) 

    model.d98_low = Param(model.nf, model.nl, initialize = d98_low) 
    model.d98_up = Param(model.nf, model.nl, initialize = d98_up) 

    model.dp_avg_low = Param(model.nl, initialize = dp_avg_low) 
    model.dp_avg_up = Param(model.nl, initialize = dp_avg_up) 

    return model
