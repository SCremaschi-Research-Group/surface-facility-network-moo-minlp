from pyomo.environ import *

def load_parameters(model):
   
    # ----------------------------------------------------------------------
    # Design bounds
    # ----------------------------------------------------------------------

    D_low = {}
    D_up = {}

    D_g1_low = {}
    D_g1_up = {}

    D_o_low = {}
    D_o_up = {}
    H_low = {}
    H_up = {}

    H_f_low = {}
    H_f_up = {}

    N_s_low = {}
    N_s_up = {}

    tau_low = {}
    tau_up = {}
    
    delP_low = {}
    delP_up = {}
    G_low = {}
    G_up = {}
    k_low = {}
    k_up = {}
    k_a = {}
    k_b = {}

    q_low = {}
    q_up = {}
    q_suml_low = {}
    q_suml_up = {}

    q_sumf_low = {}
    q_sumf_up = {}

 
    cost_K1 = {}
    cost_K2 = {}
    cost_low = {}
    cost_up = {}

    cost_o_low = {}
    cost_o_up = {}

    
    Fs2_term12_low = {}
    Fs2_term12_up = {}

    Fs2_term11_low = {}
    Fs2_term11_up = {}

    Fs2_term1_low = {}
    Fs2_term1_up = {}

    Fs2_term2_low = {}
    Fs2_term2_up = {}

    Fs2_low = {}
    Fs2_up = {}

    frac_f_low = {}
    frac_f_up = {}

    frac_p_low = {}
    frac_p_up = {}

    erosion_low = {}
    erosion_up = {}

    N_r_low = {}
    N_r_up = {}

    frac_i_low = {} #Layer-2
    frac_i_up = {}

    q_i_low= {}
    q_i_up = {}

    mp_low = {}
    mp_up = {}

    mc_i_low = {}
    mc_i_up = {}

    mp_sumfp_low = {}
    mp_sumfp_up = {}

    mp_sumf_low = {}
    mp_sumf_up = {}

    Fc2_low = {}
    Fc2_up = {}

    Fs23_low = {}
    Fs23_up = {}

    q_s_low = {}
    q_s_up = {}

   
    
    for l in model.nl:  

        # ----------------------------------------------------------------------
        # Diameter
        # ----------------------------------------------------------------------

        K1 = 0.0331 # Towler, G., & Sinnott, R. (2021)  # Constants for bundle diameter estiamtion for liner-style hydrocyclone
        n1 = 2.643 # Towler, G., & Sinnott, R. (2021)

        if l == 1: # Multi-phase Hydrocyclone (before separator)
            D_low[l] = 3  # Lower bound for diameter in inches # Rawlins et al. (2000)
            D_up[l] =  25 #30  # Upper bound for diameter in icnhes # Rawlins et al. (2000)

            D_o_low[l] = D_low[l] # Outer vessel diameter (NA)
            D_o_up[l] = D_up[l] 

            H_low[l] = 1 #NA
            H_up[l] = 9 
        
        if l == 2:  # Vertical gravity separator 
            D_low[l] = 1 / 0.0254 # (factor for m to in conversion) # Towler, G., & Sinnott, R. (2021)
            D_up[l] = 3.5 / 0.0254 # Towler, G., & Sinnott, R. (2021)

            D_o_low[l] = D_low[l] # Outer vessel diameter (NA)
            D_o_up[l] = D_up[l] 

            H_low[l] = 3 * D_low[l]
            H_up[l] = 6 * D_up[l]
        
        if l == 3:  # Vertical gravity separator (after separator)
            D_low[l] = 0.5 # Rawlins et al. (2000)    
            D_up[l] = 4 # Rawlins et al. (2000)

            

            D_o_low[l] = D_low[l] * (2 / K1) ** (1/n1)  # Outer vessel diameter (NA) # Towler, G., & Sinnott, R. (2021)
            D_o_up[l] = 1 / 0.0254 

            H_low[l] = 1 #NA
            H_up[l] = 9 

        D_g1_low[l] = D_low[l]   
        D_g1_up[l] = D_up[l]

        for f in model.nf:
            if l == 2 and f <= 2:
                
                if f == 1:
                    H_f_low[f,l] = (H_low[l] *0.5) * 0.5
                if f == 2:
                    H_f_low[f,l] = (H_low[l] *0.5) * 0.3 #NA
                H_f_up[f,l] = (H_up[l] ) 
            elif l == 2 and f == 3:
                H_f_low[f,l] = 1 / 0.0254 * 1.5
                H_f_up[f,l] = 3.5 / 0.0254 * 1.5

            else:
                H_f_low[f,l] =1
                H_f_up[f,l] = 9

        
        

        # ----------------------------------------------------------------------
        # Residence time
        # ----------------------------------------------------------------------
        for f in model.nf:
            if l == 2:  # Vertical gravity separator 
                tau_low[f,l] = 5 # min
                tau_up[f,l] = 60 # min

            if l == 1 or l == 3 or f == 3:
                tau_low[f,l] = 1
                tau_up[f,l] = 9

            

        # ----------------------------------------------------------------------
        # Pressure drop
        # ----------------------------------------------------------------------

        if l == 1:  # Multi-phase Hydrocyclone (before separator)
            delP_low[l] = 10  # in psi # Rawlins (2002)
            delP_up[l] = 75 # Rawlins (2002)

            k_a[l] = 394.45 # Derived based on data from Rawlins (2002)
            k_b[l] = 0.1788

            k_low[l] = k_a[l] * exp(k_b[l] * D_low[l]) # Derived based on data from Rawlins (2002)
            k_up[l] = k_a[l] * exp(k_b[l] * D_up[l])

            G_low[l] = 1.25 + 0.24 * model.GLR[1] # Rawlins (2002) #NA
            G_up[l] = 1.25 + 0.24 * model.GLR[1] # Rawlins (2002) #NA

        if l == 2:
            delP_low[l] = 1
            delP_up[l] = 1

            k_a[l] = 1
            k_b[l] = 1

            k_low[l] = 1
            k_up[l] = 1

            G_low[l] = 1
            G_up[l] = 1

        if l == 3:
            delP_low[l] = 5  # in psi # Rawlins (2025)
            delP_up[l] = 50 # Rawlins (2025)

            k_a[l] = 12.852 # Derived based on data from Rawlins (2025)
            k_b[l] = 1.2161

            k_low[l] = k_a[l] * exp(k_b[l] * D_low[l]) # Derived based on data from Rawlins (2025)
            k_up[l] = k_a[l] * exp(k_b[l] * D_up[l])

            G_low[l] = 1
            G_up[l] = 1

        # ----------------------------------------------------------------------
        # Flow rate
        # ----------------------------------------------------------------------
        for p in model.np:
            for f in model.nf:
                frac_p_low[p,f,l] = 10 ** -2 # 10 ** -4 # 10 ** -5
                frac_p_up[p,f,l] = 1
        
        for f in model.nf :
            frac_f_low[f,l] = 10 ** -2 #10 ** -4 #NA # 10 ** -5 # assuming a min of 1% water and max GLR to b 5
            frac_f_up[f,l] = 1 #NA
            

        for f in model.nf:
            if l == 1 :  # Multi-phase Hydrocyclone (before separator)
                if f == 1:
                    term = 1 -  model.WC[1] - model.GLR[1]
                if f == 2:
                    term = model.WC[1] 
                if f == 3:
                    term = model.GLR[1]
                
                # if l == 1:
                #     term2 = 1
                #     term21 = 1
                # if l == 3:
                #     term21 = 2
                #     term2 = 400
                q_low[f,l] =( min(model.Q[nw] for nw in model.nw) * 0.5 * term )# max(), delP_low[l] ** 0.5 * k_low[l] / G_up[l] ** 0.5 / 1000 *term * term21)
                q_up[f,l] = ( sum(model.Q[nw] for nw in model.nw) * term ) # min(), delP_up[l] ** 0.5 * k_up[l] / G_up[l] ** 0.5 / 1000 *term * term2) #delP_up[l] ** 0.5 * k_up[l] / G_low[l] ** 0.5 / 1000

          
                if f == 3: #final iteration 
                    q_suml_low[l] = min(q_low[1,l], q_low[2,l])
                    q_suml_up[l] = q_up[1,l] + q_up[2,l]
                    
                    q_sumf_low[l] = min(q_low[1,l] , q_low[2,l])
                    q_sumf_up[l] = q_up[1,l] + q_up[2,l] + q_up[3,l]

            if l == 2: #Layer-2


                q_low[f,l] = q_low[f,1] * 0.5 #3.14 / 4 * D_low[l] ** 2 * (H_low[l] - 2/ 0.0254) * 0.0254 ** 3 / 0.154 / (tau_up[f,l] / 60/ 24) / 1000
                q_up[f,l] = q_up[f,1]  #3.14 / 4 * D_up[l] ** 2 * (H_up[l] - 2 /0.0254) * 0.0254 ** 3 / 0.154 / (tau_low[f,l] / 60 / 24) / 1000
            
                if f == 3: #final iteration 
                    q_suml_low[l] = min(q_low[1,l], q_low[2,l])
                    q_suml_up[l] = q_up[1,l] + q_up[2,l]
                    
                    q_sumf_low[l] = min(q_low[1,l] , q_low[2,l])
                    q_sumf_up[l] = q_up[1,l] + q_up[2,l] + q_up[3,l]

            if l == 3: #Layer-2
                if f == 3: 
                
                    q_low[f,l] = 1 
                    q_up[f,l] =  9
                else:
                    q_low[f,l] = q_low[f,2] * 0.5 #q_low[1,1] #q_low[1,l]
                    q_up[f,l] =  q_up[f,2] #q_up[1,1] #q_up[1,l]
                if f == 3: #final iteration 
                    q_suml_low[l] =min(q_low[1,l], q_low[2,l])
                    q_suml_up[l] = q_up[1,l] + q_up[2,l]
                    
                    q_sumf_low[l] = min(q_low[1,l], q_low[2,l])
                    q_sumf_up[l] = q_up[1,l] + q_up[2,l] 
            
            for ns2 in model.ns2:
                if l == 1 or l == 2: #Layer-2
                    frac_i_low[f,l,ns2] = 1/2 
                    frac_i_up[f,l,ns2] = 1

                    q_i_low[f,l,ns2] = q_low[f,l] *0.5
                    q_i_up[f,l,ns2] = q_up[f,l]

                if l == 3:
                    frac_i_low[f,l,ns2] = 1
                    frac_i_up[f,l,ns2] = 9

                    q_i_low[f,l,ns2] = 1
                    q_i_up[f,l,ns2] = 9
        
        # ----------------------------------------------------------------------
        # No. of liners
        # ----------------------------------------------------------------------

        
        for f in model.nf:  
            if f <= 2 and l == 3:
                q_s_low[f,l] = delP_low[l] ** 0.5 * k_low[l] / G_up[l] ** 0.5 / 1000 #q_low[f,l] /  N_s_up[l]
                q_s_up[f,l] = delP_up[l] ** 0.5 * k_up[l] / G_low[l] ** 0.5 / 1000 # q_up[f,l] /  N_s_low[l]
            else:
                q_s_low[f,l] = 1 #q_low[f,l] /  N_s_up[l]
                q_s_up[f,l] = 9

        if l == 1 or l ==2: # NA
            N_s_low[l] = 1  
            N_s_up[l] = 9
            

        if l == 3: # NA
            N_s_low[l] = 2 #max(q_low[2,l] / q_s_up[2,l],2)    #2
            N_s_up[l] = 400 #min(q_up[1,l] / q_s_low[1,l],400)  #400 # E-OilGas-Upstream-Hydrocyclones-Deoiling-EN.pdf  # K1 * (Do_up[l] / D_low[l]) ** n1  # Towler, G., & Sinnott, R. (2021)      

        # ----------------------------------------------------------------------
        # Solid rate
        # ----------------------------------------------------------------------
        for f in model.nf:
            for p in model.np:
                mp_low[p,f,l] = q_low[2,l] * 2650 * 0.159 * model.vol_frac_min * 0.02 * 10 ** -3 #Addded x1000 for converting Q in thousand barrels to BPD 
                mp_up[p,f,l] = q_up[1,l] * 2650 * 0.159 * model.vol_frac_max * 10 ** -3 #*2

                if f == 3:
                    mp_low[p,f,l] = 1 #NA
                    mp_up[p,f,l] = 9


                for ns2 in model.ns2:
                    mc_i_low[p,f,l,ns2] = mp_low[p,f,l]*0.5
                    mc_i_up[p,f,l,ns2] = mp_up[p,f,l]

             
                Fc2_low[p,f,l] = 0.02
                Fc2_up[p,f,l] = 0.98

        mp_sumfp_low[l] = min(mp_low[p,2,l] for p in model.np) 
        mp_sumfp_up[l] = sum(mp_up[p,1,l] + mp_up[p,2,l] for p in model.np)
        for p in model.np:
            mp_sumf_low[p,l] = mp_low[p,2,l]
            mp_sumf_up[p,l] = mp_up[p,1,l] + mp_up[p,2,l]
        # ----------------------------------------------------------------------
        # Separation extent
        # ----------------------------------------------------------------------
        if l == 1 or l == 3: 
            for p in model.np:
                for f in model.nf:
                 # Multi-phase Hydrocyclone (before separator)
                    Fs2_term12_low[p,f,l] = 4 * 0.18
                    Fs2_term12_up[p,f,l] = 4 * 1.97

                    Fs2_term11_low[p,f,l] = exp(4 *0.18) 
                    Fs2_term11_up[p,f,l] = exp(4 * 1.97)

                    Fs2_term1_low[p,f,l] = exp(4 *0.18) - 1
                    Fs2_term1_up[p,f,l] = exp(4 * 1.97) - 1

                
                    Fs2_term2_low[p,f,l] = Fs2_term11_low[p,f,l] + exp(4) - 2
                    Fs2_term2_up[p,f,l] = Fs2_term11_up[p,f,l] + exp(4) - 2
                    
                    Fs2_low[p,f,l] = 0.02
                    Fs2_up[p,f,l] = 0.98

                    Fs23_low[p,f,l] = 0.02
                    Fs23_up[p,f,l] = 1
        elif l == 2:
            for p in model.np:
                for f in model.nf:
                    Fs2_term12_low[p,f,l] = H_f_low[f,l] * 0.0254 / (model.v_dp[p,f]) / tau_up[f,l]
                    Fs2_term12_up[p,f,l] =  H_f_up[f,l] * 0.0254 / (model.v_dp[p,f]) / tau_low[f,l]

                    Fs2_term11_low[p,f,l]  = 1 #NA
                    Fs2_term11_up[p,f,l]  = 9

                    Fs2_term1_low[p,f,l] = 1
                    Fs2_term1_up[p,f,l] = 9

                
                    Fs2_term2_low[p,f,l] = 1
                    Fs2_term2_up[p,f,l] = 9
                    
                    Fs2_low[p,f,l] = 0.02
                    Fs2_up[p,f,l] = 0.98

                    Fs23_low[p,f,l] = 0.02
                    Fs23_up[p,f,l] = 1
            
        if f == 3: #NA
            Fs2_term12_low[p,f,l] = 1
            Fs2_term12_up[p,f,l] = 9

            Fs2_term11_low[p,f,l] = 1
            Fs2_term11_up[p,f,l] = 9

            Fs2_term1_low[p,f,l] = 1
            Fs2_term1_up[p,f,l] = 9

        
            Fs2_term2_low[p,f,l] =1
            Fs2_term2_up[p,f,l] = 9
            
            Fs2_low[p,f,l] = 1
            Fs2_up[p,f,l] = 9

            Fs23_low[p,f,l] =1
            Fs23_up[p,f,l] = 9

        
        # ----------------------------------------------------------------------
        # Purchased equipment cost estimation
        # ----------------------------------------------------------------------

        if l == 1 or l ==3: # Centrifugal separators
            cost_K1[l] = 4.3612  # Turton et al. (2008)
            cost_K2[l] = 0.8764

        
        if l==2: # Vertical process vessel
            cost_K1[l] = 3.4974 
            cost_K2[l] = 0.4485


        # Equipment cost bounds
     
        cost_low[l] = 0.1#constant * term1 * term3 / term2   
        cost_up[l] = 100#cost_low[l] * 10 ** 5 #constant * term1 * term3 / term2

        cost_o_low[l] = 0.01#constant * term1 * term3 / term2   
        cost_o_up[l] = 100#cost_low[l] * 10 ** 5 #constant * term1 * term3 / term2

        # ----------------------------------------------------------------------
        # Erosion extent
        # ----------------------------------------------------------------------
        if l == 1:
            erosion_low[l] = 15 * 0.01
            erosion_up[l] = 15  #48
        if l == 3:
            erosion_low[l] = 15 * 0.01
            erosion_up[l] = 15  * 4 #12 #48
        if l==2:
            erosion_low[l] = 1 #NA
            erosion_up[l] = 9

        if l == 1 or l == 3:
            N_r_low[l] = 1
            N_r_up[l] = 10
            if l == 3:
                N_r_up[l] = 10 * 4 #12*10
        if l == 2:
            N_r_low[l] = 1
            N_r_up[l] = 1


    frac_b = {}
    for f in model.fs:
        if f == 1:
            frac_b[f] = 0.5
        if f == 2:
            frac_b[f] = 1
  
    acc_h_low = {}
    acc_h_up = {}
    void_1_low = {}
    void_1_up = {}
    void_low = {}
    void_up = {}
    ms_low = {}
    ms_up = {}
    # ----------------------------------------------------------------------
    # Accumulation
    # ----------------------------------------------------------------------
    for l in model.nl:
        if l == 1 or l ==3:
            acc_h_low[l] = 0.001  #NA
            acc_h_up[l] = 1
            void_1_low[l] = 1 #NA
            void_1_up[l] = 9
            void_low[l] = 1 #NA
            void_up[l] = 9

        
        if l == 2:
            acc_h_low[l] = 0.001  #NA
            acc_h_up[l] = 1
            void_1_low[l] = exp(-0.0142*2.65*(max(model.dp[np] for np in model.np)))
            void_1_up[l] = exp(-0.0142*2.65*(min(model.dp[np] for np in model.np)))

            void_low[l] = 1 - (1-(1-((1-0.416)*exp(-0.0142*2.65*(min(model.dp[np] for np in model.np)))+0.416)*exp(-0.829*0.0375))*0.5**0.862)
            void_up[l] = 1 - (1-(1-((1-0.416)*exp(-0.0142*2.65*(max(model.dp[np] for np in model.np)))+0.416)*exp(-0.829*0.0375))*0.5**0.862)

        ms_low[l] = min(mp_low[np,2,l] for np in model.np) 
        ms_up[l] = sum(mp_up[np,nf,l] for np in model.np for nf in model.nf)

   

    model.frac_b = Param(model.fs, initialize = frac_b)

    model.void_low = Param(model.nl, initialize =void_low) 
    model.void_up = Param(model.nl, initialize = void_up)

    model.void_1_low = Param(model.nl, initialize =void_1_low) 
    model.void_1_up = Param(model.nl, initialize = void_1_up)

    model.acc_h_low = Param(model.nl, initialize =acc_h_low) 
    model.acc_h_up = Param(model.nl, initialize = acc_h_up)

    model.ms_low = Param(model.nl, initialize = ms_low) 
    model.ms_up = Param(model.nl, initialize = ms_up)

    model.D_low = Param(model.nl, initialize = D_low) 
    model.D_up = Param(model.nl, initialize = D_up)

    model.D_g1_low = Param(model.nl, initialize = D_g1_low) 
    model.D_g1_up = Param(model.nl, initialize = D_g1_up)

    model.D_g2_low = Param(model.nl, initialize = D_g1_low) 
    model.D_g2_up = Param(model.nl, initialize = D_g1_up)

    model.D_o_low = Param(model.nl, initialize = D_o_low) 
    model.D_o_up = Param(model.nl, initialize = D_o_up)
    model.H_low = Param(model.nl, initialize = H_low) 
    model.H_up = Param(model.nl, initialize = H_up)

    model.H_f_low = Param(model.nf,model.nl, initialize = H_f_low) 
    model.H_f_up = Param(model.nf,model.nl, initialize = H_f_up)

    model.N_s_low = Param(model.nl, initialize = N_s_low) 
    model.N_s_up = Param(model.nl, initialize = N_s_up)
    model.K1 = Param(initialize=K1)
    model.n1 = Param(initialize=n1)

 
    model.tau_low = Param(model.nf, model.nl, initialize = tau_low) 
    model.tau_up = Param(model.nf, model.nl, initialize = tau_up)
    
    model.delP_low = Param(model.nl, initialize = delP_low) 
    model.delP_up = Param(model.nl, initialize = delP_up)
    model.G_low = Param(model.nl, initialize = G_low) 
    model.G_up = Param(model.nl, initialize = G_up)
    
    model.k_low = Param(model.nl, initialize = k_low) 
    model.k_up = Param(model.nl, initialize = k_up)
    
    model.k_a = Param(model.nl, initialize = k_a)
    model.k_b = Param(model.nl, initialize = k_b)
    
    model.q_low = Param(model.nf, model.nl, initialize = q_low) 
    model.q_up = Param(model.nf,model.nl, initialize = q_up)

    model.q_s_low = Param(model.nf, model.nl, initialize = q_s_low) 
    model.q_s_up = Param(model.nf,model.nl, initialize = q_s_up)

    model.frac_f_low = Param( model.nf, model.nl, initialize = frac_f_low)
    model.frac_f_up = Param( model.nf, model.nl, initialize = frac_f_up)

    model.frac_p_low = Param( model.np, model.nf, model.nl, initialize = frac_p_low)
    model.frac_p_up = Param( model.np, model.nf, model.nl, initialize = frac_p_up)

    model.q_suml_low = Param(model.nl, initialize = q_suml_low) 
    model.q_suml_up = Param(model.nl, initialize = q_suml_up)

    model.q_sumf_low = Param(model.nl, initialize = q_sumf_low) 
    model.q_sumf_up = Param(model.nl, initialize = q_sumf_up)

    model.q_g_low = Param(model.nl, initialize = q_suml_low) 
    model.q_g_up = Param(model.nl, initialize = q_suml_up)


    model.cost_K1 = Param(model.nl, initialize = cost_K1)
    model.cost_K2 = Param(model.nl, initialize = cost_K2)
    model.cost_low = Param(model.nl, initialize = cost_low)
    model.cost_up = Param(model.nl, initialize = cost_up)

    model.cost_o_low = Param(model.nl, initialize = cost_o_low)
    model.cost_o_up = Param(model.nl, initialize = cost_o_up)


    model.Fs2_term12_low = Param(model.np,model.nf,model.nl, initialize = Fs2_term12_low)
    model.Fs2_term12_up = Param(model.np,model.nf,model.nl, initialize = Fs2_term12_up)

    model.Fs2_term11_low = Param(model.np,model.nf,model.nl, initialize = Fs2_term11_low)
    model.Fs2_term11_up = Param(model.np,model.nf,model.nl, initialize = Fs2_term11_up)

    model.Fs2_term1_low = Param(model.np,model.nf,model.nl, initialize = Fs2_term1_low)
    model.Fs2_term1_up = Param(model.np,model.nf,model.nl, initialize = Fs2_term1_up)

   

    model.Fs2_term2_low = Param(model.np,model.nf,model.nl, initialize = Fs2_term1_low)
    model.Fs2_term2_up = Param(model.np,model.nf,model.nl, initialize = Fs2_term1_up)

    model.Fs2_low = Param(model.np, model.nf, model.nl, initialize = Fs2_low)
    model.Fs2_up = Param(model.np, model.nf, model.nl, initialize = Fs2_up)

  
    model.alpha = Param(initialize=4)

    model.erosion_low = Param(model.nl, initialize = erosion_low)
    model.erosion_up = Param(model.nl, initialize = erosion_up)

    model.N_r_low = Param(model.nl, initialize = N_r_low)
    model.N_r_up = Param(model.nl, initialize = N_r_up)

    model.frac_i_low = Param(  model.nf, model.nl, model.ns2,initialize = frac_i_low) #Layer-2
    model.frac_i_up = Param(  model.nf, model.nl, model.ns2, initialize = frac_i_up)

    model.q_i_low = Param(  model.nf, model.nl, model.ns2, initialize = q_i_low) #Layer-2
    model.q_i_up = Param(  model.nf, model.nl, model.ns2, initialize = q_i_up)

    model.mp_low = Param(model.np, model.nf, model.nl, initialize = mp_low) 
    model.mp_up = Param(model.np, model.nf, model.nl, initialize = mp_up) 

    model.ms_p_low = Param(model.np, model.nf, model.nl, initialize = mp_low) 
    model.ms_p_up = Param(model.np, model.nf, model.nl, initialize = mp_up) 

    model.mp_sumfp_low = Param( model.nl, initialize = mp_sumfp_low) 
    model.mp_sumfp_up = Param( model.nl, initialize = mp_sumfp_up) 

    model.mp_sumf_low = Param( model.np,model.nl, initialize = mp_sumf_low) 
    model.mp_sumf_up = Param(model.np, model.nl, initialize = mp_sumf_up) 

    model.mc2_low = Param(model.np, model.nf, model.nl, initialize = mp_low) 
    model.mc2_up = Param(model.np, model.nf, model.nl, initialize = mp_up) 

    model.me_low = Param(model.np, model.nf, model.nl, initialize = mp_low) 
    model.me_up = Param(model.np, model.nf, model.nl, initialize = mp_up) 

    model.mpT_low = Param(model.np, model.nf, model.nl, initialize = mp_low) 
    model.mpT_up = Param(model.np, model.nf, model.nl, initialize = mp_up) 

    model.Fc2_low = Param(model.np, model.nf, model.nl,initialize = Fc2_low) 
    model.Fc2_up = Param(model.np, model.nf, model.nl, initialize = Fc2_up) 

    model.Fs23_low = Param(model.np, model.nf, model.nl,initialize = Fs23_low) 
    model.Fs23_up = Param(model.np, model.nf, model.nl, initialize = Fs23_up) 



    model.mc_i_low = Param(model.np, model.nf, model.nl, model.ns2, initialize = mc_i_low)  #Layer-2
    model.mc_i_up = Param(model.np, model.nf, model.nl, model.ns2, initialize = mc_i_up) 

    model.mc12_low = Param(model.np, model.nf, model.nl,  initialize = mp_low)  #Layer-2
    model.mc12_up = Param(model.np, model.nf, model.nl,  initialize = mp_up) 

    return model
