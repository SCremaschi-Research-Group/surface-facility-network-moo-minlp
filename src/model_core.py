from pyomo.environ import *
from var_store import read_variable_from_store

def create_model(data): # 36

    model = ConcreteModel()

    # ----------------------------------------------------------------------
    # Sets
    # ----------------------------------------------------------------------
    nscale2 = 4
    model.nw = RangeSet(1, data['nwell']) #Wells
    model.np = RangeSet(1, data['nsize']) #Particle sizes
    model.nl = RangeSet(1, data['nlayer']) #Network layers
    model.ns = RangeSet(1, data['nsep']) #Facilities /Facilities transferring fluid to next layer
    model.ns2 = RangeSet(1, data['nsep']) #Facilities receiving fluid from previous layer
    model.nf = RangeSet(1, 3) #Fluid phases
    model.nr1 = RangeSet(0,nscale2-1) # No. of scales
    model.nr2 = RangeSet(0,data['seg']-1) # No. of scales
    model.fs = RangeSet(1,2)
    model.bs = RangeSet(1,9)

    model.decomp = Param(initialize = data['decomp'])
 
    model.option = Param(initialize = data['option'])
    model.nscale2 = Param(initialize = nscale2)
    model.nseg = Param(initialize = data['seg'])
    model.obj_select = Param( initialize = data['obj'])
    model.seg_inc = Param( initialize = data['seg_inc'])
    model.enable_bounds = Param( initialize = data['e_b'])
    delta={}
    for s in model.ns:
        for s2 in model.ns2:
            if s==s2:
                delta[s,s2] =1
            else:
                delta[s,s2] =0

    model.delta = Param(model.ns, model.ns2, initialize= delta)

    c_delta={}
    for l in model.nl:
        for s in model.ns:
            if s==2:
                c_delta[l,s] =1
            else:
                c_delta[l,s] =1

    model.c_delta = Param(model.nl, model.ns, initialize= c_delta)


    # model.b_N_s = Var(model.bs, model.nl, model.ns,  within=Binary)
    
    #Hand written variables
    enable = 0
    if enable == 1:
        # ----------------------------------------------------------------------
        # Implementation of facilities 
        # ----------------------------------------------------------------------
        
        model.b = Var(model.nl, model.ns,  within=Binary) #Facility selection
        
        enable = 1
        if enable == 1:
            model.ze = Var(model.nw, model.nl, model.ns, within=Binary) #Interaction between well and facilities

            #Layer-2
            model.z_i = Var(model.nf,model.nl, model.ns2,model.ns, within=Binary) #Flow interaction between layers # Flow from layer nl facility ns to facility ns2 in layer nl+1

            model.z_o = Var(model.nf,model.nl, model.ns, within=Binary) #Outflow

        # ----------------------------------------------------------------------
        # Flow splits and connections 
        # ----------------------------------------------------------------------
        
        enable = 1
        if enable == 1:
            model.frac = Var(model.nw, model.nl, model.ns, within=NonNegativeReals)
            model.frac_i = Var(model.nf, model.nl, model.ns2,model.ns,  within=NonNegativeReals) #Layer-2
            model.ze_b = Var(model.nw, model.nl, model.ns, model.fs, within=Binary) #Interaction between well and facilities
            model.z_i_b = Var(model.nf, model.nl, model.ns2,model.ns, model.fs, within=Binary) #Interaction between well and facilities

            model.b_f1 = Var(model.nf, model.nl, model.ns, within=Binary)   
        # ----------------------------------------------------------------------
        # Flow rates
        # ----------------------------------------------------------------------
        enable = 1
        if enable == 1:
            model.q = Var(model.nf, model.nl, model.ns, within=NonNegativeReals)
            model.q_suml = Var(model.nl, model.ns, within=NonNegativeReals)
            model.q_sumf = Var(model.nl, model.ns, within=NonNegativeReals)
            #model.q_g = Var(model.nl, model.ns, within=NonNegativeReals)
            

            model.q_i = Var(model.nf, model.nl, model.ns2, model.ns, within=NonNegativeReals)
            model.q_o = Var(model.nf, model.nl, model.ns,  within=NonNegativeReals)
        


            
        # ----------------------------------------------------------------------
        # Sand rates
        # ---------------------------------------------------------------------- 
        enable = 1
        if enable == 1:
            model.mp = Var(model.np, model.nf, model.nl, model.ns, within=NonNegativeReals) #kg/day amount entering each facility
            model.mc_i = Var(model.np,model.nf, model.nl, model.ns2,model.ns,  within=NonNegativeReals) #Layer-2

        enable = 1
        if enable == 1:
            model.z_i_p1 = Var(model.np,model.nf, model.nl, model.ns2,model.ns, within=Binary)  
            model.z_i_p2 = Var(model.np,model.nf, model.nl, model.ns2,model.ns, within=Binary)  

            #if model.option == 2:
            model.mc12 = Var(model.np,model.nf, model.nl, model.ns,  within=NonNegativeReals) #Layer-2
            model.b_np12_f = Var(model.np,model.nf, model.nl, model.ns, within=Binary)  

        

        # ----------------------------------------------------------------------
        # Diameters and number of liners
        # ----------------------------------------------------------------------
        enable = 1
        if enable == 1:


            model.D = Var(model.nl, model.ns,within=NonNegativeReals) # in inches

            model.D_o = Var(model.nl, model.ns,within=NonNegativeReals) # in inches

            model.D_g = Var(model.nl, model.ns, within=NonNegativeReals) # in m
            model.D_g1 = Var(model.nl, model.ns, within=NonNegativeReals) # in m
            model.D_g2 = Var(model.nl, model.ns, within=NonNegativeReals) # in m
            model.b_D_g1 = Var(model.nl, model.ns, within=Binary)
            model.b_D_g2 = Var(model.nl, model.ns, within=Binary)

            # # # model.D_o = Var(model.nl, model.ns, within=NonNegativeReals) # in inches

        # ----------------------------------------------------------------------
        # Height
        # ----------------------------------------------------------------------
        enable = 1
        if enable == 1:
            model.H = Var(model.nl, model.ns, within=NonNegativeReals) # in m
            model.H_f = Var(model.nf, model.nl, model.ns, within=NonNegativeReals) # in m


        # ----------------------------------------------------------------------
        # Residence time
        # ----------------------------------------------------------------------
        enable = 1
        if enable == 1:
            model.tau = Var(model.nf, model.nl, model.ns,within=NonNegativeReals)
        
        # ----------------------------------------------------------------------
        # Pressure drop
        # ----------------------------------------------------------------------
        enable = 1
        if enable == 1:
            model.delP = Var(model.nl, model.ns, within=NonNegativeReals) # in psi
            model.k = Var(model.nl, model.ns, within=NonNegativeReals)
            #model.G = Var(model.nl, model.ns, within=NonNegativeReals)
            # model.glr = Var(model.nl, model.ns, within=NonNegativeReals) #gas-liquid-ratio

            model.N_s = Var(model.nl, model.ns, within=NonNegativeReals) # Number of liners
            model.q_s = Var(model.nf, model.nl, model.ns, within=NonNegativeReals)


        # ----------------------------------------------------------------------
        # d50
        # ----------------------------------------------------------------------

        enable = 1
        if enable == 1:

            model.d50 = Var(model.nf,model.nl, model.ns,within=NonNegativeReals)
        
        # ----------------------------------------------------------------------
        # d2 and d98
        # ----------------------------------------------------------------------

        enable = 1
        if enable == 1:

            model.d2 = Var(model.nf,model.nl, model.ns,within=NonNegativeReals)
            model.d98 = Var(model.nf,model.nl, model.ns,within=NonNegativeReals)
        


        # ----------------------------------------------------------------------
        # Fs estimation 
        # ----------------------------------------------------------------------
        enable = 1
        if enable == 1:
        
            model.b_np1_f = Var(model.np,model.nf, model.nl, model.ns,  within=Binary) #Facility selection
            model.b_np2_f = Var(model.np,model.nf, model.nl, model.ns,  within=Binary) #Facility selection
            model.b_np3_f = Var(model.np,model.nf, model.nl, model.ns,  within=Binary) #Facility selection
            model.b_np4_f = Var(model.np,model.nf, model.nl, model.ns,  within=Binary) #Facility selection

        enable = 1
        if enable == 1:
        
            model.Fs = Var(model.np, model.nf, model.nl, model.ns,within=NonNegativeReals)  

            model.Fs1 = Var(model.np, model.nf, model.nl, model.ns,within=NonNegativeReals)
            model.Fs2 = Var(model.np, model.nf, model.nl, model.ns,within=NonNegativeReals)
            model.Fs3 = Var(model.np, model.nf, model.nl, model.ns,within=NonNegativeReals)

        
            if model.option == 2 or model.option ==1:
                model.Fs2_term12 = Var(model.np, model.nf,  model.nl, model.ns,within=NonNegativeReals)
                model.Fs2_term11 = Var(model.np, model.nf, model.nl, model.ns,within=NonNegativeReals,initialize=1)
                model.Fs2_term1 = Var(model.np, model.nf, model.nl, model.ns,within=NonNegativeReals, initialize=1)

                model.Fs2_term2 = Var(model.np, model.nf, model.nl, model.ns,within=NonNegativeReals,initialize=1)

        
        # ----------------------------------------------------------------------
        # mc - amount of sand carried
        # ----------------------------------------------------------------------
        model.Fc_T = Var(within=NonNegativeReals, bounds=(0.01,0.1))
        model.Fc_T_1 = Var(within=NonNegativeReals, bounds=(0,0.1))
        model.b_Fc_T = Var(within=Binary)

        enable = 1
        if enable == 1:
            model.Fc = Var(model.np, model.nf, model.nl, model.ns,within=NonNegativeReals)


            model.mc = Var(model.np, model.nf, model.nl, model.ns, within=NonNegativeReals) #kg/day amount carried out from each facility
            model.mc_o = Var(model.np, model.nf, model.nl, model.ns,  within=NonNegativeReals) #kg/day amount carried out from each facility

            
            model.me = Var(model.np, model.nf, model.nl, model.ns,within=NonNegativeReals)
            model.mpT = Var(model.np, model.nf, model.nl, model.ns,within=NonNegativeReals)
            model.b_e_f = Var(model.np,model.nf,model.nl, model.ns, within=Binary) #summation of b_np1_f to b_np3_f



            model.Fc2 = Var(model.np, model.nf, model.nl, model.ns,within=NonNegativeReals)
                
            model.Fs23 = Var(model.np, model.nf, model.nl, model.ns,within=NonNegativeReals)
            model.b_e_f2 = Var(model.np,model.nf,model.nl, model.ns, within=Binary) #summation of b_np2_f to b_np3_f


            model.mc1 = Var(model.np, model.nf, model.nl, model.ns,within=NonNegativeReals)
            model.mc2 = Var(model.np, model.nf, model.nl, model.ns,within=NonNegativeReals)
            model.mc3 = Var(model.np, model.nf, model.nl, model.ns,within=NonNegativeReals)

            
        
        # ----------------------------------------------------------------------
        # dp_avg for erosion extent
        # ----------------------------------------------------------------------
        enable = 1
        if enable == 1:
            model.dp_avg = Var( model.nl, model.ns, within=NonNegativeReals)
            model.frac_p = Var(model.np,model.nf,model.nl, model.ns, within=NonNegativeReals)
            model.b_p1 = Var(model.np,model.nf,model.nl, model.ns, within=Binary) #summation of b_np1_f to b_np3_f
            model.bp1 = Var(model.nl, model.ns, within=Binary) #Presence of solid
            
            if model.option == 2:
                model.mp_sumfp = Var(model.nl, model.ns, within=NonNegativeReals) #kg/day amount carried out from each facility

        # ----------------------------------------------------------------------
        # Erosion extent
        # ----------------------------------------------------------------------
        enable = 1
        if enable == 1:   
            model.erosion = Var(model.nl, model.ns, within=NonNegativeReals)


        # ----------------------------------------------------------------------
        # No. of replacements for 10 years operation
        # ----------------------------------------------------------------------

        enable = 1
        if enable == 1:
            model.N_r = Var(model.nl, model.ns, within=NonNegativeReals) # No. of replacements

            model.N_r1 = Var(model.nl, model.ns, within=NonNegativeReals) # No. of replacements
            model.N_r2 = Var(model.nl, model.ns, within=NonNegativeReals) # No. of replacements
            model.b_N_r1 = Var(model.nl, model.ns,  within=Binary)
            model.b_N_r2 = Var(model.nl, model.ns,  within=Binary)
                            
        # ----------------------------------------------------------------------
        # Equipment cost
        # ----------------------------------------------------------------------
        enable = 1
        if enable == 1:
            model.cost = Var(model.nl, model.ns, within=NonNegativeReals)
            model.cost_o = Var(model.nl, model.ns, within=NonNegativeReals)
            model.cost_T = Var(within=NonNegativeReals, bounds=(0.01,10000))

        # ----------------------------------------------------------------------
        # Accumulation
        # ----------------------------------------------------------------------
        enable = 1
        if enable == 1:
            
            model.void_1 = Var(model.nl, model.ns, within=NonNegativeReals)
            model.void = Var(model.nl, model.ns, within=NonNegativeReals)
            model.ms = Var(model.nl, model.ns, within=NonNegativeReals)

            model.b_h1 = Var(model.nl, model.ns, within=Binary)
            model.b_h2 = Var(model.nl, model.ns, within=Binary)
            model.b_h = Var(model.nl, model.ns, within=Binary)

        model.acc_h = Var(model.nl, model.ns, within=NonNegativeReals)
        model.acc_h_max = Var(within=NonNegativeReals, bounds=(0.01,1))

        model.acc_h_max_1 = Var(within=NonNegativeReals, bounds=(0,1))
        model.b_acc_h_max = Var(within=Binary)

    # ============================================================
    # COMPLETE VARIABLE SPECIFICATION LIST (ALL VARIABLES)
    # ============================================================
    
    VAR_SPECS = {
    
    "b_N_s"      : ((model.bs, model.nl, model.ns), Binary),
    # ========================================================
    # Facility selection
    # ========================================================

    "b"      : ((model.nl, model.ns), Binary),

    # ========================================================
    # Well interactions
    # ========================================================

    "ze"     : ((model.nw, model.nl, model.ns), Binary),
    "z_i"    : ((model.nf, model.nl, model.ns2, model.ns), Binary),
    "z_o"    : ((model.nf, model.nl, model.ns), Binary),

    # ========================================================
    # Flow splits
    # ========================================================

    "frac"   : ((model.nw, model.nl, model.ns), NonNegativeReals),
    "frac_i" : ((model.nf, model.nl, model.ns2, model.ns), NonNegativeReals),

    "ze_b"   : ((model.nw, model.nl, model.ns, model.fs), Binary),
    "z_i_b"  : ((model.nf, model.nl, model.ns2, model.ns, model.fs), Binary),
    "q_i_b"  : ((model.nf, model.nl, model.ns2, model.ns, model.fs), NonNegativeReals),

    "b_f1"   : ((model.nf, model.nl, model.ns), Binary),

    # ========================================================
    # Flow rates
    # ========================================================

    "q"      : ((model.nf, model.nl, model.ns), NonNegativeReals),
    "q_suml" : ((model.nl, model.ns), NonNegativeReals),
    "q_sumf" : ((model.nl, model.ns), NonNegativeReals),

    "q_i"    : ((model.nf, model.nl, model.ns2, model.ns), NonNegativeReals),
    "q_o"    : ((model.nf, model.nl, model.ns), NonNegativeReals),

    # pressure related flow
    "q_s"    : ((model.nf, model.nl, model.ns), NonNegativeReals),

    # ========================================================
    # Sand rates
    # ========================================================

    "mp"     : ((model.np, model.nf, model.nl, model.ns), NonNegativeReals),
    "mp_d"     : ((model.np, model.nf, model.nl, model.ns), NonNegativeReals),
    "mc_i"   : ((model.np, model.nf, model.nl, model.ns2, model.ns), NonNegativeReals),
    "mc_i_b"   : ((model.np, model.nf, model.nl, model.ns2, model.ns,model.fs), NonNegativeReals),

    "z_i_p1" : ((model.np, model.nf, model.nl, model.ns2, model.ns), Binary),
    "z_i_p2" : ((model.np, model.nf, model.nl, model.ns2, model.ns), Binary),

    "mc12"   : ((model.np, model.nf, model.nl, model.ns), NonNegativeReals),

    "b_np12_f" : ((model.np, model.nf, model.nl, model.ns), Binary),

    # ========================================================
    # Diameters
    # ========================================================

    "D"      : ((model.nl, model.ns), NonNegativeReals),
    "D_o"    : ((model.nl, model.ns), NonNegativeReals),


    # ========================================================
    # Height
    # ========================================================

    "H"      : ((model.nl, model.ns), NonNegativeReals),
    "H_f"    : ((model.nf, model.nl, model.ns), NonNegativeReals),

    # ========================================================
    # Residence time
    # ========================================================

    "tau"    : ((model.nf, model.nl, model.ns), NonNegativeReals),

    # ========================================================
    # Pressure drop
    # ========================================================

    "delP"   : ((model.nl, model.ns), NonNegativeReals),
    "k"      : ((model.nl, model.ns), NonNegativeReals),

    "N_s"    : ((model.nl, model.ns), NonNegativeIntegers),

    # ========================================================
    # Particle sizes
    # ========================================================

    "d50"    : ((model.nf, model.nl, model.ns), NonNegativeReals),
    "d2"     : ((model.nf, model.nl, model.ns), NonNegativeReals),
    "d98"    : ((model.nf, model.nl, model.ns), NonNegativeReals),

    # ========================================================
    # Fs estimation
    # ========================================================

    "b_np1_f" : ((model.np, model.nf, model.nl, model.ns), Binary),
    "b_np2_f" : ((model.np, model.nf, model.nl, model.ns), Binary),
    "b_np3_f" : ((model.np, model.nf, model.nl, model.ns), Binary),
    "b_np4_f" : ((model.np, model.nf, model.nl, model.ns), Binary),

    "Fs"     : ((model.np, model.nf, model.nl, model.ns), NonNegativeReals),
    "Fs1"    : ((model.np, model.nf, model.nl, model.ns), NonNegativeReals),
    "Fs2"    : ((model.np, model.nf, model.nl, model.ns), NonNegativeReals),
    "Fs3"    : ((model.np, model.nf, model.nl, model.ns), NonNegativeReals),

    "Fs2_term12" : ((model.np, model.nf, model.nl, model.ns), NonNegativeReals),
    "Fs2_term11" : ((model.np, model.nf, model.nl, model.ns), NonNegativeReals),
    "Fs2_term1"  : ((model.np, model.nf, model.nl, model.ns), NonNegativeReals),
    "Fs2_term2"  : ((model.np, model.nf, model.nl, model.ns), NonNegativeReals),

    # ========================================================
    # Carryover
    # ========================================================

    "Fc_T"   : ((), NonNegativeReals, (0.01,1)),
    "Fc_T_1" : ((), NonNegativeReals, (0,1)),
    "b_Fc_T" : ((), Binary),

    "Fc"     : ((model.np, model.nf, model.nl, model.ns), NonNegativeReals),

    "mc"     : ((model.np, model.nf, model.nl, model.ns), NonNegativeReals),
    "mc_o"   : ((model.np, model.nf, model.nl, model.ns), NonNegativeReals),

    "me"     : ((model.np, model.nf, model.nl, model.ns), NonNegativeReals),
    "mpT"    : ((model.np, model.nf, model.nl, model.ns), NonNegativeReals),
    "ms_p"    : ((model.np, model.nf, model.nl, model.ns), NonNegativeReals),

    "b_e_f"  : ((model.np, model.nf, model.nl, model.ns), Binary),

    "Fc2"    : ((model.np, model.nf, model.nl, model.ns), NonNegativeReals),
    "Fs23"   : ((model.np, model.nf, model.nl, model.ns), NonNegativeReals),

    "b_e_f2" : ((model.np, model.nf, model.nl, model.ns), Binary),

    "mc1"    : ((model.np, model.nf, model.nl, model.ns), NonNegativeReals),
    "mc2"    : ((model.np, model.nf, model.nl, model.ns), NonNegativeReals),
    "mc3"    : ((model.np, model.nf, model.nl, model.ns), NonNegativeReals),

    # ========================================================
    # Erosion inputs
    # ========================================================

    "dp_avg" : ((model.nl, model.ns), NonNegativeReals),

    "frac_p" : ((model.np, model.nf, model.nl, model.ns), NonNegativeReals),

    "b_p1"   : ((model.np, model.nf, model.nl, model.ns), Binary),
    "bp1"    : ((model.nl, model.ns), Binary),
    "ms"     : ((model.nl, model.ns), NonNegativeReals),



    # ========================================================
    # Erosion output
    # ========================================================

    "erosion" : ((model.nl, model.ns), NonNegativeReals),

    # ========================================================
    # Replacement
    # ========================================================

    "N_r"   : ((model.nl, model.ns), NonNegativeIntegers),
  

    # ========================================================
    # Cost
    # ========================================================

    "cost"   : ((model.nl, model.ns), NonNegativeReals),
    "cost_o" : ((model.nl, model.ns), NonNegativeReals),

    "cost_T" : ((), NonNegativeReals, (0.01,10000)),

    # ========================================================
    # Accumulation
    # ========================================================

    "void"   : ((model.nl, model.ns), NonNegativeReals),
    "void_1" : ((model.nl, model.ns), NonNegativeReals),


    "b_h1"   : ((model.nl, model.ns), Binary),
    "b_h2"   : ((model.nl, model.ns), Binary),
    "b_h"    : ((model.nl, model.ns), Binary),

    "acc_h"      : ((model.nl, model.ns), NonNegativeReals),

    "acc_h_max"  : ((), NonNegativeReals, (0.01,1)),
    "acc_h_max_1": ((), NonNegativeReals, (0,1)),

    "b_acc_h_max": ((), Binary),

    }
    
    for varname, spec in VAR_SPECS.items():

        index_sets = spec[0]
        domain     = spec[1]
        bounds     = spec[2] if len(spec) > 2 else None

        # read stored values
        fix = read_variable_from_store(varname, {})

        # --------------------------------------------------------
        # Create Param
        # --------------------------------------------------------

        if index_sets == ():

            setattr(
                model,
                f"{varname}_fix",
                Param(
                    initialize=fix if isinstance(fix,(int,float)) else 0,
                    mutable=True
                )
            )

        else:

            setattr(
                model,
                f"{varname}_fix",
                Param(
                    *index_sets,
                    initialize=lambda m,*idx,fix=fix: fix.get(idx,0),
                    mutable=True
                )
            )

        # --------------------------------------------------------
        # Create Var initialized from Param
        # --------------------------------------------------------

        if index_sets == ():

            setattr(
                model,
                varname,
                Var(
                    within=domain,
                    bounds=bounds,
                    initialize=getattr(model,f"{varname}_fix")
                )
            )

            

        else:

            setattr(
                model,
                varname,
                Var(
                    *index_sets,
                    within=domain,
                    bounds=bounds,
                    initialize=getattr(model,f"{varname}_fix")
                )
            )


    # attach to model
    model.VAR_SPECS = VAR_SPECS
    model.set_time = Param(initialize = 30) # in days
    
    # ----------------------------------------------------------------------
    # Objectives
    # ----------------------------------------------------------------------
    o= value(model.obj_select)
    
    def Objrule(model): 
        if o == 1 or o == 8 or o == 9 or o == 12 or o == 15 or o == 16:
            return model.Fc_T #Objective for minimizing sand carried 
        if o == 2 or o == 5 or o ==6 or o == 13 or o == 14:
            return model.acc_h_max #minimizing the maximum of sand accumulation ratio
        if o == 3 or o == 4 or o == 7 or o == 10 or o == 11:
            return model.cost_T # minimize cost

                                            
    model.o = Objective(rule= Objrule, sense=minimize)
    

    return model


