from pyomo.environ import *
import math

from reformulation_function import bigM_relaxation, bigM_relaxation2, IndexSpec, add_log_reformulation_constraints


def add_constraints(model,obj_bounds,initial_scheme,seg_o_lb_min,seg_o_ub_min,o_ub2_decomp,o1):
    
    model.reform = ConstraintList()

    # ----------------------------------------------------------------------
    # Fix binaries for Initialized MINLP cuts
    # ----------------------------------------------------------------------
    
    enable =1
    if enable == 1 and model.enable_bounds == 1 and model.option == 1 :

        if initial_scheme == 3: # MINLP initialization scheme 
            
            @model.Constraint(model.nw, model.np, model.nf,model.nl, model.ns)    #
            def a46c_rule(model, nw, np,nf, nl, ns):

                return model.b[nl,ns] <=  model.b_fix[nl,ns]            

 
        if initial_scheme == 1:
            def fix_all_binary_variables(model, VAR_SPECS):

                for varname, spec in VAR_SPECS.items():

                    domain = spec[1]

                    if domain is not Binary:
                        continue

                    var_obj = getattr(model, varname)

                    # Scalar binary
                    if not var_obj.is_indexed():

                        if var_obj.value is None:
                            raise RuntimeError(f"{varname} has no initialized value")

                        var_obj.fix(var_obj.value)

                    # Indexed binary
                    else:

                        for idx in var_obj:

                            if var_obj[idx].value is None:
                                raise RuntimeError(f"{varname}{idx} not initialized")

                            var_obj[idx].fix(var_obj[idx].value)
        
            fix_all_binary_variables(model, model.VAR_SPECS)

        if initial_scheme == 2:
            # @model.Constraint(model.nl, model.ns)    #
            # def a46c23c_rule(model, nl, ns):
            
            #     return  model.N_s[nl,ns] >=  model.N_s_fix[nl,ns]


            @model.Constraint(model.nl, model.ns)    #
            def a46c23_rule(model, nl, ns):
            
                return  model.D[nl,ns] >= 0.8 * model.D_fix[nl,ns]
            
            @model.Constraint(model.nl, model.ns)    #
            def a46c23b_rule(model, nl, ns):
            
                return  model.D[nl,ns] <= 1.2 * model.D_fix[nl,ns]
            
            @model.Constraint(model.nw, model.np, model.nf,model.nl, model.ns)    #
            def a46c_rule(model, nw, np,nf, nl, ns):

                return model.b[nl,ns] == model.b_fix[nl,ns]            
              
            
            @model.Constraint(model.nw, model.np, model.nf,model.nl,model.ns2, model.ns)    #
            def a46c4_rule(model, nw, np,nf, nl,ns2, ns):

                return model.frac_i[nf,nl,ns2,ns] == model.frac_i_fix[nf,nl,ns2,ns]
            
            @model.Constraint(model.nw, model.np, model.nf,model.nl,model.ns2, model.ns)    #
            def a46c42_rule(model, nw, np,nf, nl,ns2, ns):

                return model.z_i[nf,nl,ns2,ns] == model.z_i_fix[nf,nl,ns2,ns]

            @model.Constraint(model.nw, model.np, model.nf,model.nl, model.ns)    #
            def a46c3_rule(model, nw, np,nf, nl, ns):

                return model.frac[nw,nl,ns] == model.frac_fix[nw,nl,ns] #+ model.na2[nw,nl,ns]
            
        
          
                     
    # ----------------------------------------------------------------------
    # Implementation of facilities 
    # ----------------------------------------------------------------------

    enable = 1
    if enable == 1: 

        @model.Constraint(model.nw, model.np, model.nf,model.nl, model.ns)    #to break symmetry
        def a46c2b_rule(model, nw, np,nf, nl, ns):
            if ns>=2:
                return model.b[nl,ns] <=  model.b[nl,ns-1]
            else:
                return Constraint.Skip
            
        
        @model.Constraint(model.nw, model.nl, model.ns) # Facility implemeted when there is input from well
        def a11_rule(model, nw, nl, ns): 
            if nl == 1:
                return model.ze[nw,nl,ns] <= model.b[nl,ns]  # Inflow from well exists Eqs. (11) 
            if nl == 2:
                return model.ze[nw,nl,ns] <= model.b[nl,ns] #Eq. (11)
            if nl == 3:
                return model.ze[nw,nl,ns] == 0 # No inflow from well exists #Eq. (20)
            
        @model.Constraint(model.nf, model.nl, model.ns) # Outflow only from implemented facilities
        def a44_rule(model, nf, nl, ns): 
            if nl == 1:
                return model.z_o[nf,nl,ns] <= model.b[nl,ns] *0  #Eq. (21) # No outflow # 1 if only layer 1 exists #Eq. (19)
            if nl == 2:
                return model.z_o[nf,nl,ns] <= model.b[nl,ns] #Extra constraint satisfied by Eq. (18)
            if nl == 3:
                if nf == 3:
                    return model.z_o[nf,nl,ns] == 0 # Eq. (21)
                else:
                    return model.z_o[nf,nl,ns] <= model.b[nl,ns] #Extra constraint satisfied by Eq. (18)
            
    enable = 1 #Layer-2
    if enable == 1:
        @model.Constraint( model.nl, model.ns, model.nf, model.ns2) # Outflow to subsequent layers only to implemented facilities
        def a20_rule(model, nl, ns, nf, ns2): 
            if nl == 1:
                return model.z_i[nf,nl,ns2,ns] <= sum(model.delta[ns,ns2] * model.b_f1[nf,nl+1,ns] for ns in model.ns)     #Eq. (15)
            if nl == 2 and (nf <= 2):
                return model.z_i[nf,nl,ns2,ns] <= sum(model.delta[ns,ns2] * model.b_f1[nf,nl+1,ns] for ns in model.ns) #Eq. (15)
            if nl == 2 and (nf == 3): # Gas is not transferred past layer 2
                return model.z_i[nf,nl,ns2,ns] == 0 #Eq. (22)
            if nl == 3: # THere is only outflow past layer 3
                return model.z_i[nf,nl,ns2,ns] == 0 #Eq. (22)
            else:
                return Constraint.Skip
            
        @model.Constraint(model.nl, model.ns, model.nf, model.ns2) # Eq. (19)
        def a10_rule(model, nl, ns, nf, ns2) : 
            if nl == 1 :
                return sum ( model.ze[nw,nl,ns] for nw in model.nw)  >= model.b[nl,ns]
            elif nl == 2: 
                return sum( model.ze[nw,nl,ns] for nw in model.nw) + sum(model.delta[ns,ns2 ] * sum(model.z_i[nf,nl-1,ns2,ns] for nf in model.nf for ns in model.ns) for ns2 in model.ns2) >= model.b[nl,ns]
                #return sum( model.ze[nw,nl,ns] for nw in model.nw) + sum(model.delta[ns,ns2 ]* model.z_i[nf,nl-1,ns2,ns] for nf in model.nf for ns in model.ns) >= model.b[nl,ns]

            else:
                #return Constraint.Skip
                #return  sum(model.delta[ns,ns2] * model.z_i[nf,nl-1,ns2,ns] for nf in model.nf for ns in model.ns) >=   model.b[nl,ns]
                return  sum(model.delta[ns,ns2] * sum(model.z_i[nf,nl-1,ns2,ns] for nf in model.nf for ns in model.ns) for ns2 in model.ns2) >= model.b[nl,ns]
            
    # # ----------------------------------------------------------------------
    # # Flow splits and connections 
    # # ----------------------------------------------------------------------

    enable =1
    if enable == 1: 
       
        model.a13 = Set(initialize=['lower1', 'upper1', 'lower2', 'upper2']) #Representative variable #Doesn't add any nonlinearity
        @model.Constraint(model.nw, model.nl, model.ns,  model.a13) # Split fraction of flow from each well     
        def a13_rule(model, nw, nl, ns,  bound):      
            LHS = model.frac[nw,nl,ns] #Eq. (14)
            big_M = 10 
            binary = model.ze[nw,nl,ns]
            RHS1 = sum(model.ze_b[nw,nl,ns,fs] * model.frac_b[fs] for fs in model.fs)  #fraction is determined based on the selected splitting fraction
            RHS2 = RHS1
            RHS3 = 0
            return bigM_relaxation(LHS, RHS1, RHS2, RHS3, big_M, binary, bound)
        
        @model.Constraint(model.nw, model.nl, model.ns) #Eq.(13) # One of the splitting fractions is selected per well      
        def a13b_rule(model, nw, nl, ns): 
            
            return sum(model.ze_b[nw,nl,ns,fs]  for fs in model.fs) >= -10 *(1-model.ze[nw,nl,ns])+  1
        
        @model.Constraint(model.nw, model.nl, model.ns) #Eq.(13) # One of the splitting fractions is selected per well      
        def a13b2_rule(model, nw, nl, ns): 
            
            return sum(model.ze_b[nw,nl,ns,fs]  for fs in model.fs) <= 10 *(1-model.ze[nw,nl,ns])+  1
        
        @model.Constraint(model.nw) #Eq. (14)  # Summation of outflow fraction from each well should be 1 
        def a14_rule(model, nw): 
            return sum(model.frac[nw,nl,ns] for nl in model.nl for ns in model.ns) == 1 

    enable = 1 #Layer-2
    if enable == 1:    

        model.a13c = Set(initialize=['lower1', 'upper1', 'lower2', 'upper2'])    #Representative variable
        @model.Constraint(model.nf, model.nl, model.ns, model.ns2, model.a13c) # Split fraction of flow from each well      
        def a13c_rule(model, nf, nl, ns, ns2, bound):      
            LHS =  model.frac_i[nf,nl,ns2,ns] #Eq. (17)
            big_M = 10 
            binary = model.z_i[nf,nl,ns2,ns]
            RHS1 = sum(model.z_i_b[nf,nl,ns2,ns,fs] * model.frac_b[fs] for fs in model.fs) #fraction is determined based on the selected splitting fraction
            RHS2 = RHS1
            RHS3 = 0
            return bigM_relaxation(LHS, RHS1, RHS2, RHS3, big_M, binary, bound)

        
        @model.Constraint(model.nf, model.nl, model.ns, model.ns2) # Split fraction of flow from each well      
        def a13d_rule(model, nf, nl, ns, ns2):      
            return  sum(model.z_i_b[nf,nl,ns2,ns,fs] for fs in model.fs) == model.z_i[nf,nl,ns2,ns] #Eq. (17)
           

        
        model.a9b = Set(initialize=['lower1', 'upper1', 'lower2', 'upper2'])    
        @model.Constraint(model.nf, model.nl, model.ns, model.ns2, model.a9b) # Split fraction of flow from facilities
        def a9b_rule(model, nf, nl, ns, ns2, bound):   
            if nl == 1 and nf >= 2:  # all fluids are split equatlly when entering from layer 1 to layer 2 since no fluids separation occcurs in layer 1 
                LHS = model.frac_i[nf,nl,ns2,ns] #Eq. (23)
                big_M = 10 
                binary = model.z_i[nf,nl,ns2,ns]
                RHS1 = model.frac_i[nf-1,nl,ns2,ns]
                RHS2 = model.frac_i[nf-1,nl,ns2,ns]
                RHS3 = 0
                return bigM_relaxation(LHS, RHS1, RHS2, RHS3, big_M, binary, bound)
            else:
                return Constraint.Skip
            
             
        
        model.a21 = Set(initialize=['lower1', 'upper1', 'lower2', 'upper2'])    #Eq. (18)
        @model.Constraint(model.nf, model.nl, model.ns,  model.a21) # Summation of flow transfer and outflow should be 1 #Either transfer or outflow is enforced
        def a21_rule(model, nf, nl, ns,  bound):  
            LHS = sum(model.frac_i[nf,nl,ns2,ns] for ns2 in model.ns2) + model.z_o[nf,nl,ns]
            big_M = 10 
            binary = model.b_f1[nf,nl,ns] #Introduced additional variable to represent fluid presence in a faiclity
            RHS1 = 1
            RHS2 = 1
            RHS3 = 0
            return bigM_relaxation(LHS, RHS1, RHS2, RHS3, big_M, binary, bound) 
        
        
        @model.Constraint(model.nf, model.nl, model.ns) # Summation of flow transfer and outflow should be 1 #Either transfer or outflow is enforced
        def a21b_rule(model, nf, nl, ns):  
            if nl == 3:
                return sum(model.b_f1[nf,nl,ns] for nf in model.nf) == model.b[nl,ns] # eq. (24)
            else:
                return model.b_f1[nf,nl,ns] <= model.b[nl,ns] #Extra constraint
           
    
    # ----------------------------------------------------------------------
    # Flow rates
    # ----------------------------------------------------------------------

    enable = 1
    if enable == 1:
    
        model.a12 = Set(initialize=['lower1', 'upper1', 'lower2', 'upper2']) #  
        @model.Constraint(model.nf, model.nl, model.ns,  model.a12)    
        def a12_rule(model, nf, nl, ns, bound):

            LHS = model.q[nf,nl,ns] 
            big_M = 10 * model.q_up[nf,nl]  
            binary = model.b_f1[nf,nl,ns]
            if nl == 1:
                if nf == 1:
                    RHS1 =  sum(model.frac[nw,nl,ns] * (1 - model.WC[nw]-model.GLR[nw]) * model.Q[nw] for nw in model.nw) #Eq (26)
                if nf == 2:
                    RHS1 = sum(model.frac[nw,nl,ns] * model.WC[nw] * model.Q[nw] for nw in model.nw) 
                if nf == 3:
                    RHS1 =  sum(model.frac[nw,nl,ns] * model.GLR[nw] * model.Q[nw] for nw in model.nw) 
        
            elif nl == 2 :
                if nf == 1: #Eq (28)
                    RHS1 = sum( model.delta[ns,ns2] * sum(model.q_i[nf,nl-1,ns2,ns] for ns in model.ns) for ns2 in model.ns2) + sum(model.frac[nw,nl,ns] * (1 - model.WC[nw]-model.GLR[nw]) * model.Q[nw] for nw in model.nw)
                if nf == 2:
                    RHS1 = sum( model.delta[ns,ns2] * sum(model.q_i[nf,nl-1,ns2,ns] for ns in model.ns) for ns2 in model.ns2) + sum(model.frac[nw,nl,ns] * model.WC[nw] * model.Q[nw] for nw in model.nw)
                if nf == 3:
                    RHS1 = sum( model.delta[ns,ns2] * sum(model.q_i[nf,nl-1,ns2,ns] for ns in model.ns) for ns2 in model.ns2) + sum(model.frac[nw,nl,ns] * model.GLR[nw] * model.Q[nw] for nw in model.nw)

            elif nf == 3 and nl == 3:    
                RHS1 = 0    
            
            elif nl == 3 : #and ns == ns2
                RHS1 = sum( model.delta[ns,ns2] * sum(model.q_i[nf,nl-1,ns2,ns] for ns in model.ns) for ns2 in model.ns2)
            else:
                return Constraint.Skip
                
            RHS2 = RHS1
            RHS3 = 0
            return bigM_relaxation(LHS, RHS1, RHS2, RHS3, big_M, binary, bound)
        
        
        model.a12d = Set(initialize=['lower1', 'upper1', 'lower2', 'upper2'])   
        @model.Constraint(model.nf, model.nw, model.nl, model.ns, model.ns2, model.a12d)    
        def a12d_rule(model, nf, nw, nl, ns, ns2, bound):

            LHS = model.q_suml[nl,ns] 
            big_M = 10 * model.q_suml_up[nl]  
            binary = model.b[nl,ns]
            RHS1 = (model.q[1,nl,ns] + model.q[2,nl,ns]) 
            RHS2 = RHS1
            RHS3 = 0
            return bigM_relaxation(LHS, RHS1, RHS2, RHS3, big_M, binary, bound)
        
        model.a12e = Set(initialize=['lower1', 'upper1', 'lower2', 'upper2'])   
        @model.Constraint(model.nf, model.nw, model.nl, model.ns, model.ns2, model.a12e)    
        def a12e_rule(model, nf, nw, nl, ns, ns2, bound):

            LHS = model.q_sumf[nl,ns] 
            big_M = 10 * model.q_sumf_up[nl]  
            binary = model.b[nl,ns]
            if nl ==3: 
                RHS1 = (model.q[1,nl,ns] + model.q[2,nl,ns] )
            else:

                RHS1 = (model.q[1,nl,ns] + model.q[2,nl,ns] + model.q[3,nl,ns])
            RHS2 = RHS1
            RHS3 = 0
            return bigM_relaxation(LHS, RHS1, RHS2, RHS3, big_M, binary, bound)

            
        model.a12b = Set(initialize=['lower1', 'upper1', 'lower2', 'upper2'])   # OUtflow definition #Eq. (29)
        @model.Constraint(model.nf, model.nw, model.nl, model.ns, model.ns2, model.a12b)    
        def a12b_rule(model, nf, nw, nl, ns, ns2, bound):

            LHS = model.q_o[nf,nl,ns] 
            big_M = 10 * model.q_up[nf,nl]  
            binary = model.z_o[nf,nl,ns] 
            RHS1 = model.q[nf,nl,ns] 
            RHS2 = RHS1
            RHS3 = 0
            return bigM_relaxation(LHS, RHS1, RHS2, RHS3, big_M, binary, bound)
        

        @model.Constraint(model.nf)    # Summation of outflow equals inflow # Extra constraint
        def a19c_rule(model, nf):
            if nf == 1:
                return sum(model.q_o[nf,nl,ns] for nl in model.nl for ns in model.ns) == sum((1 - model.WC[nw]-model.GLR[nw]) * model.Q[nw] for nw in model.nw)
        
            if nf == 2:
                return sum(model.q_o[nf,nl,ns] for nl in model.nl for ns in model.ns)  == sum(( model.WC[nw]) * model.Q[nw] for nw in model.nw)
        
            if nf == 3:
                return sum(model.q_o[nf,nl,ns] for nl in model.nl for ns in model.ns)  == sum((model.GLR[nw]) * model.Q[nw] for nw in model.nw)
        
    enable = 1 #Layer-2
    if enable == 1:
        model.a19_l4 = Set(initialize=['lower1', 'upper1', 'lower2', 'upper2'])  #variable bounds 
        @model.Constraint(model.nf,  model.nl, model.ns, model.ns2, model.a19_l4)    
        def a19_l4_rule(model, nf,  nl, ns, ns2, bound):
            LHS = model.q_i[nf,nl,ns2,ns]
            big_M = 10 * model.q_i_up[nf,nl,ns2] 
            binary = model.z_i[nf,nl,ns2,ns]
            RHS1 = model.q_i_low[nf,nl,ns2] 
            RHS2 = model.q_i_up[nf,nl,ns2] 
            RHS3 = 0
            return bigM_relaxation(LHS, RHS1, RHS2, RHS3, big_M, binary, bound)
        
        model.a19_l5 = Set(initialize=['lower1', 'upper1', 'lower2', 'upper2'])    #Extra variable for expression
        @model.Constraint(model.nf,  model.nl, model.ns, model.ns2, model.a19_l5)    
        def a19_l5_rule(model, nf,  nl, ns, ns2, bound):
            LHS = model.frac_i[nf,nl,ns2,ns]
            big_M = 10 * model.frac_i_up[nf,nl,ns2] 
            binary = model.z_i[nf,nl,ns2,ns]
            RHS1 = model.frac_i_low[nf,nl,ns2] 
            RHS2 = model.frac_i_up[nf,nl,ns2] 
            RHS3 = 0
            return bigM_relaxation(LHS, RHS1, RHS2, RHS3, big_M, binary, bound)
        
       
        model.a19 = Set(initialize=['lower1', 'upper1', 'lower2', 'upper2'])   #Extra variable for expression
        @model.Constraint(model.nf,  model.nl, model.ns, model.ns2,model.fs, model.a19)    
        def a19_rule(model, nf,  nl, ns, ns2,fs, bound):
            LHS = model.q_i_b[nf,nl,ns2,ns,fs]
            big_M = 10 * model.q_i_up[nf,nl,ns2] 
            binary = model.z_i_b[nf,nl,ns2,ns,fs]
            RHS1 = (model.frac_b[fs]) * model.q[nf,nl,ns] 
            RHS2 = RHS1
            RHS3 = 0
            return bigM_relaxation(LHS, RHS1, RHS2, RHS3, big_M, binary, bound)
        
        model.a19b = Set(initialize=['lower1', 'upper1', 'lower2', 'upper2']) # Eq. (27)  
        @model.Constraint(model.nf,  model.nl, model.ns, model.ns2,model.a19b)    
        def a19b_rule(model, nf,  nl, ns, ns2, bound):
            LHS = model.q_i[nf,nl,ns2,ns]
            big_M = 10 * model.q_i_up[nf,nl,ns2]
            binary = model.z_i[nf,nl,ns2,ns]
            RHS1 = sum(model.q_i_b[nf,nl,ns2,ns,fs] for fs in model.fs)
            RHS2 = RHS1
            RHS3 = 0
            return bigM_relaxation(LHS, RHS1, RHS2, RHS3, big_M, binary, bound)
            
        if model.option == 2:

            index_specs = [
                IndexSpec("nf", model.nf),
                IndexSpec("nl", model.nl),                
                IndexSpec("ns", model.ns),               
                IndexSpec("nr1", model.nr1),
                IndexSpec("nr2", model.nr2),
            ]

        

            add_log_reformulation_constraints(
                model=model,
                reform_block=model.reform,
                reformulation_specs=[IndexSpec("nf", model.nf),IndexSpec("nl", model.nl)],
                index_specs=index_specs,
                v_name="q",
                binary_control=model.b_f1
            )

           
            
          
    # ----------------------------------------------------------------------
    # Fluid properties
    # ----------------------------------------------------------------------

    # ----------------------------------------------------------------------
    # Density - mixed
    # ----------------------------------------------------------------------
    enable = 1
    if enable == 1:

    

        if model.option == 2:


            index_specs = [
                IndexSpec("nl", model.nl),
                IndexSpec("ns", model.ns),
                IndexSpec("nr1", model.nr1),
                IndexSpec("nr2", model.nr2),
            ]

          

            add_log_reformulation_constraints(
                model=model,
                reform_block=model.reform,
                reformulation_specs=[IndexSpec("nl", model.nl)],
                index_specs=index_specs,
                v_name="q_sumf",
                binary_control=model.b
            )

            add_log_reformulation_constraints(
                model=model,
                reform_block=model.reform,
                reformulation_specs=[IndexSpec("nl", model.nl)],
                index_specs=index_specs,
                v_name="q_suml",
                binary_control=model.b
            )

    
         
    # ----------------------------------------------------------------------
    # Sand rates
    # ----------------------------------------------------------------------  
    
    enable = 1
    if enable == 1:


   
        # @model.Constraint(model.np, model.nf, model.nw, model.nl, model.ns, model.ns2)    
        # def a33_l82_rule(model, np, nf, nw, nl, ns, ns2):
        #     if nl >= 2:
        #         return sum(model.mp[np,nf,nl,ns] for ns in model.ns) == sum(model.mc_i[np,nf,nl-1,ns2,ns] for ns2 in model.ns2)
        #     else:
        #         return Constraint.Skip
            
        @model.Constraint(model.np, model.nf, model.nw, model.nl, model.ns, model.ns2)    
        def a33_l92_rule(model, np, nf, nw, nl, ns, ns2):
            if nl <= 2:
                return sum(model.mc_i[np,nf,nl,ns2,ns] for ns2 in model.ns2) + model.mc_o[np,nf,nl,ns] == (model.mc[np,nf,nl,ns]  )
            else:
                return model.mc_o[np,nf,nl,ns] == model.mc[np,nf,nl,ns] #Constraint.Skip
            
        model.a33 = Set(initialize=['lower1', 'upper1', 'lower2', 'upper2'])    
        @model.Constraint(model.np, model.nf, model.nw, model.nl, model.ns, model.ns2, model.a33)    
        def a33_rule(model, np, nf, nw, nl, ns, ns2, bound):
                    
            constant1 = 0.159 # conversion of BPD to m**3
            constant2 = 2650 # conversion of vol rate to mass rate of soilds (kg/day)
            constant = constant1 * constant2

            LHS = model.mp_d[np,nf,nl,ns] #kg /day
            big_M = 10 * model.mp_up[np,nf,nl]
            binary = model.b[nl,ns]
            if nf == 3:
                RHS1 = 0
            elif nl == 1:
                RHS1 = constant * sum(model.vol_frac[np,nf,nw] *  model.frac[nw,nl,ns] * model.Q[nw] for nw in model.nw)
            elif nl == 2:
                RHS1 = sum( model.delta[ns,ns2] *sum(model.mc_i[np,nf,nl-1,ns2,ns]  for ns in model.ns) for ns2 in model.ns2) + constant * sum(model.vol_frac[np,nf,nw] *  model.frac[nw,nl,ns] * model.Q[nw] for nw in model.nw)
            elif nl == 3:
                RHS1 = sum( model.delta[ns,ns2] *sum(model.mc_i[np,nf,nl-1,ns2,ns]  for ns in model.ns) for ns2 in model.ns2)
            else:
                return Constraint.Skip
            RHS2 = RHS1
            RHS3 = 0
            return bigM_relaxation(LHS, RHS1, RHS2, RHS3, big_M, binary, bound)  
        
        model.a33_d = Set(initialize=['lower1', 'upper1', 'lower2', 'upper2'])    
        @model.Constraint(model.np, model.nf, model.nw, model.nl, model.ns, model.ns2, model.a33_d)    
        def a33_d_rule(model, np, nf, nw, nl, ns, ns2, bound):
        
            LHS = model.mp[np,nf,nl,ns] #kg /day
            big_M = 10 * model.mp_up[np,nf,nl]
            binary = model.b_p1[np,nf,nl,ns]
            RHS1 = model.mp_d[np,nf,nl,ns]
            RHS2 = RHS1
            RHS3 = 0
            return bigM_relaxation(LHS, RHS1, RHS2, RHS3, big_M, binary, bound) 


        model.a33_l2 = Set(initialize=['lower1', 'upper1', 'lower2', 'upper2'])    
        @model.Constraint(model.np, model.nf, model.nw, model.nl, model.ns, model.ns2, model.a33_l2)    
        def a33_l2_rule(model, np, nf, nw, nl, ns, ns2, bound):
            
            LHS = model.mc_i[np,nf,nl,ns2,ns] #kg /day
            big_M = 10 * model.mc_i_up[np,nf,nl,ns2]
            binary = model.z_i_p1[np,nf,nl,ns2,ns]
            if nf == 3:
                RHS1 = 0
                RHS2= 0
            else:
                RHS1 = model.mc_i_low[np,nf,nl,ns2]
                RHS2 = model.mc_i_up[np,nf,nl,ns2]
            RHS3 = 0
            return bigM_relaxation(LHS, RHS1, RHS2, RHS3, big_M, binary, bound)
        
    enable = 1 #layer 2
    if enable == 1:
        model.a33_l3 = Set(initialize=['lower1', 'upper1', 'lower2', 'upper2'])   # Particle-binary selected based on the fluid-based binary 
        @model.Constraint(model.np, model.nf, model.nw, model.nl, model.ns, model.ns2, model.a33_l3)    
        def a33_l3_rule(model, np, nf, nw, nl, ns, ns2, bound):
            
            LHS = model.z_i_p1[np,nf,nl,ns2,ns] + model.z_i_p2[np,nf,nl,ns2,ns] #kg /day
            big_M = 10 
            binary = model.z_i[nf,nl,ns2,ns]

            if nf <= 2 and nl <= 2:
                RHS1 = 1
            else:
                RHS1 = 0
            RHS2= RHS1
           
            RHS3 = 0
            return bigM_relaxation(LHS, RHS1, RHS2, RHS3, big_M, binary, bound)
        
        @model.Constraint(model.np, model.nf, model.nw, model.nl, model.ns, model.ns2)    
        def a33_l4_rule(model, np, nf, nw, nl, ns, ns2):
            
            return  model.mc_i[np,nf,nl,ns2,ns] >= - model.mc_i_up[np,nf,nl,ns2] * (1-model.z_i_p2[np,nf,nl,ns2,ns]) + 0
        
        @model.Constraint(model.np, model.nf, model.nw, model.nl, model.ns, model.ns2)    
        def a33_l5_rule(model, np, nf, nw, nl, ns, ns2):
            
            return  model.mc_i[np,nf,nl,ns2,ns] <=  model.mc_i_up[np,nf,nl,ns2] * (1-model.z_i_p2[np,nf,nl,ns2,ns]) + model.mc_i_low[np,nf,nl,ns2] #10 ** -5

        model.a33_l8= Set(initialize=['lower1', 'upper1', 'lower2', 'upper2']) # Separation performance     
        @model.Constraint(model.np, model.nf, model.nl, model.ns2, model.ns, model.a33_l8)    
        def a33_l8_rule(model, np, nf, nl, ns2,ns, bound):
            

            #if (nl == 1 or nl == 3) or (nl == 2 and nf == 1):
                
            LHS = model.z_i_p1[np,nf,nl,ns2,ns]
            big_M = 10 
            binary = model.z_i[nf,nl,ns2,ns]
            RHS1 =  model.b_np2_f[np,nf,nl,ns] + model.b_np1_f[np,nf,nl,ns]
            RHS2 = RHS1
            RHS3 = 0
            return bigM_relaxation(LHS, RHS1, RHS2, RHS3, big_M, binary, bound)
         
        
        
       
        model.a33_l1 = Set(initialize=['lower1', 'upper1', 'lower2', 'upper2'])    
        @model.Constraint(model.np, model.nf, model.nw, model.nl, model.ns, model.ns2, model.a33_l1)    
        def a33_l1_rule(model, np, nf, nw, nl, ns, ns2, bound):

            LHS = model.mc_i[np,nf,nl,ns2,ns] #kg /day
            big_M = 10 * model.mp_up[np,nf,nl]
            binary = model.z_i_p1[np,nf,nl,ns2,ns]
            RHS1 =  sum(model.mc_i_b[np,nf,nl,ns2,ns,fs] for fs in model.fs) #model.mc12[np,nf,nl,ns] * model.frac_i[nf,nl,ns2,ns]
            RHS2 = RHS1
            RHS3 = 0
            return bigM_relaxation(LHS, RHS1, RHS2, RHS3, big_M, binary, bound) 
        
        model.a33_l1b = Set(initialize=['lower1', 'upper1', 'lower2', 'upper2'])    
        @model.Constraint(model.np, model.nf, model.nw, model.nl, model.ns, model.ns2, model.fs, model.a33_l1b)    
        def a33_l1b_rule(model, np, nf, nw, nl, ns, ns2,fs, bound):

            LHS = model.mc_i_b[np,nf,nl,ns2,ns,fs] #kg /day
            big_M = 10 * model.mp_up[np,nf,nl]
            binary =model.z_i_b[nf,nl,ns2,ns,fs]
            RHS1 =  model.mc12[np,nf,nl,ns] * model.frac_b[fs] #model.mc12[np,nf,nl,ns] * model.frac_i[nf,nl,ns2,ns]
            RHS2 = RHS1
            RHS3 = 0
            return bigM_relaxation(LHS, RHS1, RHS2, RHS3, big_M, binary, bound)
        
        @model.Constraint(model.np, model.nf, model.nw, model.nl, model.ns, model.ns2, model.fs)    
        def a33_l1c_rule(model, np, nf, nw, nl, ns, ns2,fs):
            return sum(model.z_i_b[nf,nl,ns2,ns,fs] for fs in model.fs ) == model.z_i[nf,nl,ns2,ns]

        
      
        model.a33_l6= Set(initialize=['lower1', 'upper1', 'lower2', 'upper2']) # Separation performance     
        @model.Constraint(model.np, model.nf, model.nl, model.ns, model.a33_l6)    
        def a33_l6_rule(model, np, nf, nl, ns, bound):
             
            LHS = model.mc12[np,nf,nl,ns]
            big_M = 10 * model.mp_up[np,nf,nl]
            binary = model.b_np12_f[np,nf,nl,ns]
            RHS1 =  model.mc2[np,nf,nl,ns] + model.mc1[np,nf,nl,ns]  
            RHS2 = RHS1
            RHS3 = 0
            return bigM_relaxation(LHS, RHS1, RHS2, RHS3, big_M, binary, bound)
        
        model.a33_l7= Set(initialize=['lower1', 'upper1', 'lower2', 'upper2']) # Separation performance     
        @model.Constraint(model.np, model.nf, model.nl, model.ns, model.a33_l7)    
        def a33_l7_rule(model, np, nf, nl, ns, bound):
                
            LHS = model.b_np12_f[np,nf,nl,ns]
            big_M = 10 
            binary = model.b_f1[nf,nl,ns]
            RHS1 = model.b_np2_f[np,nf,nl,ns] + model.b_np1_f[np,nf,nl,ns]
            RHS2 = RHS1
            RHS3 = 0
            return bigM_relaxation(LHS, RHS1, RHS2, RHS3, big_M, binary, bound)
        
           


    # ----------------------------------------------------------------------
    # Design 
    # ----------------------------------------------------------------------

    # ----------------------------------------------------------------------
    # Diameters and number of liners
    # ----------------------------------------------------------------------

    enable = 1
    if enable == 1:
        model.a3 = Set(initialize=['lower1', 'upper1', 'lower2', 'upper2'])  # Diameter in inches  
        @model.Constraint(model.nl, model.ns, model.a3)   
        def a3_rule(model, nl, ns, bound): # in inches
            LHS = model.D[nl,ns]
            big_M = 10 * model.D_up[nl] 
            binary = model.b[nl,ns]
            RHS1 = model.D_low[nl]
            RHS2 = model.D_up[nl]  
           
            RHS3 = 0
            return bigM_relaxation(LHS, RHS1, RHS2, RHS3, big_M, binary, bound)
      
  
        model.a17 = Set(initialize=['lower1', 'upper1', 'lower2', 'upper2'])  # Outer vessel Diameter in inches  
        @model.Constraint(model.nl, model.ns, model.a17)   
        def a17_rule(model, nl, ns, bound):
            LHS = model.D_o[nl,ns]
            big_M = 10 * model.D_o_up[nl]  
            binary = model.b[nl,ns]
            if nl == 3:
                RHS1 = model.D_o_low[nl]
                RHS2 = model.D_o_up[nl]  
            else:
                RHS1 = model.D[nl,ns]
                RHS2 = model.D[nl,ns]  
            RHS3 = 0
            return bigM_relaxation(LHS, RHS1, RHS2, RHS3, big_M, binary, bound)
        
        if model.option == 1:
            model.a18 = Set(initialize=['lower1', 'upper1', 'lower2', 'upper2'])  # Outer vessel Diameter estimation 
            @model.Constraint(model.nl, model.ns, model.a18)   
            def a18_rule(model, nl, ns, bound):
               
                LHS = model.D_o[nl,ns]
                big_M = 10 * model.D_o_up[nl]  
                binary = model.b[nl,ns]
                if nl == 3:
                    RHS1 = model.D[nl,ns] * (model.N_s[nl,ns] / model.K1) ** (1/model.n1) # Towler, G., & Sinnott, R. (2021)
                else:
                    RHS1 = model.D[nl,ns]

                RHS2 = RHS1 
                RHS3 = 0

                return bigM_relaxation(LHS, RHS1, RHS2, RHS3, big_M, binary, bound)
               
        if model.option == 2:
            model.a18 = Set(initialize=['lower1', 'upper1'])  # Outer vessel Diameter estimation 
            @model.Constraint(model.nl, model.ns, model.a18)   
            def a18_rule(model, nl, ns, bound):
                if nl == 3:
                    term1 = sum(model.log_D_o[nl,ns,nr1,nr2] -log10(model.D_o_sf1[nl,nr1]) * model.b_log_D_o[nl,ns,nr1,nr2] for nr1 in model.nr1 for nr2 in model.nr2) 
                    big_M = 10 * log10(model.D_o_ub[nl,0,model.nseg-1])
                    binary = model.b[nl,ns]
                    N_s_term = sum(model.log_N_s[nl,ns,nr1,nr2] - log10(model.N_s_sf1[nl,nr1]) * model.b_log_N_s[nl,ns,nr1,nr2] for nr1 in model.nr1 for nr2 in model.nr2)
                    D_term =  sum(model.log_D[nl,ns,nr1,nr2] -log10(model.D_sf1[nl,nr1]) * model.b_log_D[nl,ns,nr1,nr2] for nr1 in model.nr1 for nr2 in model.nr2) 

                    term2 = ( 
                    + D_term
                        + (1/model.n1) *N_s_term
                        - (1/model.n1) * log10(model.K1)                 
                        
                    )
                    LHS = term1 - term2

                    return bigM_relaxation2(LHS,  big_M, binary, bound)
                else:
                    return Constraint.Skip
                
            index_specs = [
                 
                    IndexSpec("nl", model.nl),
                    IndexSpec("ns", model.ns),
                    IndexSpec("nr1", model.nr1),
                    IndexSpec("nr2", model.nr2),
                ]
                
            add_log_reformulation_constraints(
                model=model,
                reform_block=model.reform,
                reformulation_specs=[IndexSpec("nl", model.nl)],
                index_specs=index_specs,
                v_name="D_o",
                binary_control=model.b
            )

    
    # ----------------------------------------------------------------------
    # Residence time
    # ----------------------------------------------------------------------

    enable  = 1 #Layer-2
    if enable == 1:
        model.a4 = Set(initialize=['lower1', 'upper1', 'lower2', 'upper2'])  
        @model.Constraint(model.nf, model.nl, model.ns, model.a4)   
        def a4_rule(model, nf, nl, ns, bound):
            
            LHS = model.tau[nf,nl,ns]  # in min
            big_M = 10 * model.tau_up[nf,nl] 
            binary = model.b[nl,ns]
            RHS1 = model.tau_low[nf,nl]
            if nl == 2 and nf <= 2:
                RHS2 = model.tau_up[nf,nl]  
            else: 
                RHS2 = model.tau_low[nf,nl]  
            RHS3 = 0

            return bigM_relaxation(LHS, RHS1, RHS2, RHS3, big_M, binary, bound)  
        
        if model.option == 2:
            index_specs = [
                    IndexSpec("nf", model.nf),
                    IndexSpec("nl", model.nl),
                    IndexSpec("ns", model.ns),
                    IndexSpec("nr1", model.nr1),
                    IndexSpec("nr2", model.nr2),
                ]
                
            add_log_reformulation_constraints(
                model=model,
                reform_block=model.reform,
                reformulation_specs=[IndexSpec("nf", model.nf),IndexSpec("nl", model.nl)],
                index_specs=index_specs,
                v_name="tau",
                binary_control=model.b_f1
            )
        
    # ----------------------------------------------------------------------
    # Height
    # ----------------------------------------------------------------------
    enable = 1 #Layer-2
    if enable == 1:
        @model.Constraint(model.nl, model.ns)   
        def a34_d_rule(model, nl, ns):
            if nl == 2:

                return model.H_f[2,nl,ns] >= - model.H_f_up[2,nl] * (1- model.b[nl,ns] ) + 0.3 * (model.H[nl,ns] - model.H_f[3,nl,ns])
            else:
                return Constraint.Skip
            
        @model.Constraint(model.nl, model.ns)   
        def a34_d2_rule(model, nl, ns):
            if nl == 2:

                return model.H_f[1,nl,ns] >= - model.H_f_up[1,nl] * (1- model.b[nl,ns] ) + 0.5 * (model.H[nl,ns] - model.H_f[3,nl,ns])
            else:
                return Constraint.Skip


        model.a34 = Set(initialize=['lower1', 'upper1', 'lower2', 'upper2'])  # Height estimation for vertical gravity separator in m
        @model.Constraint(model.nl, model.ns, model.a34)   
        def a34_rule(model, nl, ns, bound):

            LHS = model.H[nl,ns]
            big_M = 10 * model.H_up[nl]
            binary = model.b[nl,ns]
            RHS1 =  model.H_low[nl]
            RHS2 =  model.H_up[nl]
            RHS3 = 0

            return bigM_relaxation(LHS, RHS1, RHS2, RHS3, big_M, binary, bound)
        
        model.a34b = Set(initialize=['lower1', 'upper1', 'lower2', 'upper2'])  # H/D bounds are enforced
        @model.Constraint(model.nl, model.ns, model.a34b)   
        def a34b_rule(model, nl, ns, bound):
            if nl == 2:
                LHS = model.H[nl,ns]
                big_M = 10 * model.H_up[nl]
                binary = model.b[nl,ns]
                RHS1 =  3 * model.D[nl,ns]
                RHS2 =  6 * model.D[nl,ns]
                RHS3 = 0

                return bigM_relaxation(LHS, RHS1, RHS2, RHS3, big_M, binary, bound)
            else:
                return Constraint.Skip
        
        model.a34_l1 = Set(initialize=['lower1', 'upper1', 'lower2', 'upper2'])  # Height estimation for vertical gravity separator in m
        @model.Constraint(model.nf, model.nl, model.ns, model.a34_l1)   
        def a34_l1_rule(model, nf, nl, ns, bound):
           
            LHS = model.H_f[nf,nl,ns]
            big_M = 10 * model.H_f_up[nf,nl]
            binary = model.b_f1[nf,nl,ns]
            RHS1 =  model.H_f_low[nf,nl]
            if nl ==2:
                RHS2 =  model.H_f_up[nf,nl]
            else:
                RHS2 =  model.H_f_low[nf,nl]
            RHS3 = 0

            return bigM_relaxation(LHS, RHS1, RHS2, RHS3, big_M, binary, bound)
           
        @model.Constraint( model.nl, model.ns)   # Height estimation for vertical gravity separator in m
        def a22b_rule(model, nl, ns):       
            if nl == 2 :
                return sum(model.H_f[nf,nl,ns] for nf in model.nf) == model.H[nl,ns]
            else:
                return Constraint.Skip
            
        model.a22_l2 = Set(initialize=['lower1', 'upper1', 'lower2', 'upper2'])  # Height estimation for vertical gravity separator in m
        @model.Constraint(model.nf, model.nl, model.ns, model.a22_l2)   
        def a22_l2_rule(model, nf, nl, ns, bound):
            
            if nl == 2 and nf == 3:
                LHS = model.H_f[nf,nl,ns]
                big_M = 10 * model.H_f_up[nf,nl]
                binary = model.b_f1[nf,nl,ns]
                RHS1 =1.5 * model.D[nl,ns] #* model.D_g[nl,ns]  
                RHS2 = RHS1
                RHS3 = 0
                return bigM_relaxation(LHS, RHS1, RHS2, RHS3, big_M, binary, bound)
            else:
                return Constraint.Skip
      

        if model.option == 1: # or model.option ==2:
           
                
            model.a22 = Set(initialize=['lower1', 'upper1', 'lower2', 'upper2'])  # Height estimation for vertical gravity separator in m
            @model.Constraint(model.nf, model.nl, model.ns, model.a22)   
            def a22_rule(model, nf, nl, ns, bound):
                constant1 = 0.159 # barrel to m**3
                constant2 = 24 * 60 # day to min
                constant3 = 0.0254 ** 3 # m3 to in conv
                constant4 = 1000 #conversion of thousand barrel to barrel
                constant = constant1 / constant2 / constant3 * constant4
              
                area = 3.14 / 4 * model.D[nl,ns] ** 2 

                if nl == 2 and nf <=2:
                    LHS = model.H_f[nf,nl,ns] 
                    big_M = 10 * model.H_f_up[nf,nl]
                    binary = model.b_f1[nf,nl,ns]
                    RHS1 = model.q[nf,nl,ns] * constant / area * model.tau[nf,nl,ns] 
                    RHS2 = RHS1
                    RHS3 = 0
                    return bigM_relaxation(LHS, RHS1, RHS2, RHS3, big_M, binary, bound)
              
                else:
                    return Constraint.Skip
                
                
        
        if model.option == 2:


            model.a22_l1 = Set(initialize=['lower1', 'upper1'])  # Height estimation for vertical gravity separator in m
            @model.Constraint(model.nf, model.nl, model.ns, model.a22_l1)   
            def a22_l1_rule(model, nf, nl, ns, bound):
                constant1 = 0.159 # barrel to m**3
                constant2 = 24 * 60 # day to min
                constant3 = 0.0254 ** 3 # m3 to in conv
                constant4 = 1000 #conversion of thousand barrel to barrel
                constant = constant1 / constant2 / constant3 * constant4
              

                area_cons = 3.14 / 4 

                if nl == 2 and nf <=2:
                    term1 = sum( model.log_H_f[nf,nl,ns,nr1,nr2] for nr1 in model.nr1 for nr2 in model.nr2 )
                    big_M = 10 * log10(model.H_f_ub[nf,nl,0,model.nseg-1])
                    binary = model.b_f1[nf,nl,ns]
                    
                    term2 = ( log10(constant) - log10(area_cons)
                    + sum(model.log_q[nf,nl,ns,nr1,nr2] -log10(model.q_sf1[nf,nl,nr1]) * model.b_log_q[nf,nl,ns,nr1,nr2] for nr1 in model.nr1 for nr2 in model.nr2)
                      + sum(model.log_tau[nf,nl,ns,nr1,nr2] -log10(model.tau_sf1[nf,nl,nr1]) * model.b_log_tau[nf,nl,ns,nr1,nr2] for nr1 in model.nr1 for nr2 in model.nr2)
                       - 2 * sum(model.log_D[nl,ns,nr1,nr2] -log10(model.D_sf1[nl,nr1]) * model.b_log_D[nl,ns,nr1,nr2] for nr1 in model.nr1 for nr2 in model.nr2)                    
                     + sum(log10(model.H_f_sf1[nf,nl,nr1]) * model.b_log_H_f[nf,nl,ns,nr1,nr2] for nr1 in model.nr1 for nr2 in model.nr2)
                    )
                    LHS = term1 - term2

                    return bigM_relaxation2(LHS,  big_M, binary, bound)
              
                else:
                    return Constraint.Skip
                
            
           
                
        
        
            index_specs = [               
                    IndexSpec("nl", model.nl),
                    IndexSpec("ns", model.ns),
                    IndexSpec("nr1", model.nr1),
                    IndexSpec("nr2", model.nr2),
                ]
                
            add_log_reformulation_constraints(
                model=model,
                reform_block=model.reform,
                reformulation_specs=[IndexSpec("nl", model.nl)],
                index_specs=index_specs,
                v_name="H",
                binary_control=model.b
            )

            add_log_reformulation_constraints(
                model=model,
                reform_block=model.reform,
                reformulation_specs=[IndexSpec("nl", model.nl)],
                index_specs=index_specs,
                v_name="D",
                binary_control=model.b
            )

            index_specs = [   
                    IndexSpec("nf", model.nf),            
                    IndexSpec("nl", model.nl),
                    IndexSpec("ns", model.ns),
                    IndexSpec("nr1", model.nr1),
                    IndexSpec("nr2", model.nr2),
                ]

            add_log_reformulation_constraints(
                model=model,
                reform_block=model.reform,
                reformulation_specs=[IndexSpec("nf", model.nf),IndexSpec("nl", model.nl)],
                index_specs=index_specs,
                v_name="H_f",
                binary_control=model.b_f1
            )

        

    # ----------------------------------------------------------------------
    # Pressure drop
    # ----------------------------------------------------------------------
    enable = 1
    if enable == 1:
        model.a26b = Set(initialize=['lower1', 'upper1', 'lower2', 'upper2'])  # Flow split between the liners
        @model.Constraint(model.nf, model.nl, model.ns, model.a26b)   
        def a26b_rule(model, nf, nl, ns, bound):
            
            LHS =model.q_s[nf,nl,ns] 
            big_M = 10 * model.q_s_up[nf,nl] 
            binary = model.b_f1[nf,nl,ns]
            
            if nl == 3:
                RHS1 = model.q_s_low[nf,nl] 
                RHS2 = model.q_s_up[nf,nl] 
            else:
                RHS1 = model.q_s_low[nf,nl] 
                RHS2 = model.q_s_low[nf,nl] 

            RHS3 = 0       
            return bigM_relaxation(LHS, RHS1, RHS2, RHS3, big_M, binary, bound)
        
      
            
        
        model.a23 = Set(initialize=['lower1', 'upper1', 'lower2', 'upper2'])  # No. of liners for third-layer hydrocyclones
        @model.Constraint(model.nl, model.ns, model.a23)   
        def a23_rule(model, nl, ns, bound):
            LHS = model.N_s[nl,ns]
            big_M = 10 * model.N_s_up[nl]
            binary = model.b[nl,ns]
            RHS1 =  model.N_s_low[nl]
            if nl <= 2:
                RHS2 =  model.N_s_low[nl] 
            else:
                RHS2 =  model.N_s_up[nl] 
            RHS3 = 0       
            return bigM_relaxation(LHS, RHS1, RHS2, RHS3, big_M, binary, bound)
        
        if model.option == 1:
            model.a26 = Set(initialize=['lower1', 'upper1', 'lower2', 'upper2'])  # Flow split between the liners
            @model.Constraint(model.nf, model.nl, model.ns, model.a26)   
            def a26_rule(model, nf, nl, ns, bound):
                if nl == 3:
                    LHS = model.q[nf,nl,ns] 
                    big_M = 10 * model.q_up[nf,nl] 
                    binary = model.b_f1[nf,nl,ns]
                    RHS1 =  model.q_s[nf,nl,ns]* model.N_s[nl,ns]
                    RHS2 =  RHS1 
                    RHS3 = 0       
                    return bigM_relaxation(LHS, RHS1, RHS2, RHS3, big_M, binary, bound)
                else:
                    return Constraint.Skip
            
        if model.option == 2:
            model.a26 = Set(initialize=['lower1', 'upper1'])  # Flow split between the liners
            @model.Constraint(model.nf, model.nl, model.ns, model.a26)   
            def a26_rule(model, nf, nl, ns, bound):
                if nl == 3 and nf <= 2:
                    N_s_term =sum(model.log_N_s[nl,ns,nr1,nr2] - log10(model.N_s_sf1[nl,nr1]) * model.b_log_N_s[nl,ns,nr1,nr2] for nr1 in model.nr1 for nr2 in model.nr2)
                    
                    term1 = sum(model.log_q[nf,nl,ns,nr1, nr2] for nr1 in model.nr1 for nr2 in model.nr2)
                    big_M = 10 * log10(model.q_ub[nf,nl,0,model.nseg-1])
                    binary = model.b_f1[nf,nl,ns]
                    term2 = ( N_s_term
                            + sum(model.log_q_s[nf,nl,ns,nr1,nr2] - log10(model.q_s_sf1[nf,nl,nr1]) * model.b_log_q_s[nf,nl,ns,nr1,nr2] for nr1 in model.nr1 for nr2 in model.nr2)
                            + sum(log10(model.q_sf1[nf,nl,nr1]) * model.b_log_q[nf,nl,ns,nr1,nr2] for nr1 in model.nr1 for nr2 in model.nr2)
                            )
                    LHS = term1 - term2
                    
                    return bigM_relaxation2(LHS, big_M, binary, bound)
                else:
                    return Constraint.Skip
            
            index_specs = [
            IndexSpec("nl", model.nl),
            IndexSpec("ns", model.ns),
            IndexSpec("nr1", model.nr1),
            IndexSpec("nr2", model.nr2),
        ]
            
            add_log_reformulation_constraints(
                model=model,
                reform_block=model.reform,
                reformulation_specs=[IndexSpec("nl", model.nl)],
                index_specs=index_specs,
                v_name="N_s",
                binary_control=model.b
            )
            index_specs = [
            IndexSpec("nf", model.nf),
            IndexSpec("nl", model.nl),
            IndexSpec("ns", model.ns),
            IndexSpec("nr1", model.nr1),
            IndexSpec("nr2", model.nr2),
        ]

            add_log_reformulation_constraints(
                model=model,
                reform_block=model.reform,
                reformulation_specs=[IndexSpec("nf", model.nf),IndexSpec("nl", model.nl)],
                index_specs=index_specs,
                v_name="q_s",
                binary_control=model.b_f1
            )

            


        model.a5 = Set(initialize=['lower1', 'upper1', 'lower2', 'upper2'])  # hydrocyclones operating pressure
        @model.Constraint(model.nl, model.ns, model.a5)   
        def a5_rule(model, nl, ns, bound): 
            LHS = model.delP[nl,ns] # in psi
            big_M = 10 * model.delP_up[nl]
            binary = model.b[nl,ns]
            RHS1 =  model.delP_low[nl]
            if nl == 2:
                RHS2 =  model.delP_low[nl]
            else:

                RHS2 =  model.delP_up[nl] 
            RHS3 = 0    
            return bigM_relaxation(LHS, RHS1, RHS2, RHS3, big_M, binary, bound)
    
        model.a5b = Set(initialize=['lower1', 'upper1', 'lower2', 'upper2'])  # hydrocyclones operating pressure
        @model.Constraint(model.nl, model.ns, model.a5b)   
        def a5b_rule(model, nl, ns, bound): 
            LHS = model.k[nl,ns] # in psi
            big_M = 10 * model.k_up[nl]
            binary = model.b[nl,ns]
            
            RHS1 =  model.k_low[nl]
            if nl == 2:
                RHS2 = model.k_low[nl]
            else:
                RHS2 =  model.k_up[nl] 
            RHS3 = 0     # denominator term
            return bigM_relaxation(LHS, RHS1, RHS2, RHS3, big_M, binary, bound)
        
        if model.option == 2:
            index_specs = [
                IndexSpec("nl", model.nl),
                IndexSpec("ns", model.ns),
                IndexSpec("nr1", model.nr1),
                IndexSpec("nr2", model.nr2),
            ]
            
            add_log_reformulation_constraints(
                model=model,
                reform_block=model.reform,
                reformulation_specs=[IndexSpec("nl", model.nl)],
                index_specs=index_specs,
                v_name="k",
                binary_control=model.b
            )

            add_log_reformulation_constraints(
                model=model,
                reform_block=model.reform,
                reformulation_specs=[IndexSpec("nl", model.nl)],
                index_specs=index_specs,
                v_name="delP",
                binary_control=model.b
            )


        if model.option == 1 :
            model.a2 = Set(initialize=['lower1', 'upper1', 'lower2', 'upper2']) # k-estimation   # Equality constraint
            @model.Constraint(model.nl, model.ns, model.a2)   
            def a2_rule(model, nl, ns, bound):
                if nl == 2:
                    return Constraint.Skip
                else:
                    
                    LHS = model.k[nl,ns]
                    big_M = 10 * model.k_up[nl]
                    binary = model.b[nl,ns]
                    RHS1 =  model.k_a[nl] * exp(model.k_b[nl] * model.D[nl,ns]) # Derived based on data from Rawlins (2002) and Rawlins (2025)
                    RHS2 =  RHS1 
                    RHS3 = 0
                    return bigM_relaxation(LHS, RHS1, RHS2, RHS3, big_M, binary, bound)
                
        if model.option == 2 :
            model.a2_l1 = Set(initialize=['lower1', 'upper1']) # k-estimation   # Equality constraint
            @model.Constraint(model.nl, model.ns, model.a2_l1)   
            def a2_l1_rule(model, nl, ns, bound):
                if nl == 2:
                    return Constraint.Skip
                else:

                    term1 = sum(model.log_k[nl,ns,nr1,nr2] for nr1 in model.nr1 for nr2 in model.nr2)
                    term2 =  (log10(model.k_a[nl]) * sum(model.b_log_k[nl,ns,nr1,nr2] for nr1 in model.nr1 for nr2 in model.nr2 ) 
                              + model.k_b[nl] * model.D[nl,ns] / log(10) 
                              + sum(log10(model.k_sf1[nl,nr1]) * model.b_log_k[nl,ns,nr1,nr2] for nr1 in model.nr1 for nr2 in model.nr2)
                      )  # Derived based on data from Rawlins (2002) and Rawlins (2025)

                    big_M = 10 * log10(model.k_ub[nl,0,model.nseg-1])
                    binary = model.b[nl,ns]
                    LHS =  term1 - term2 
                    
                    return bigM_relaxation2(LHS, big_M, binary, bound)
    
     

        if model.option == 1 :
            model.a25 = Set(initialize=['lower1', 'upper1', 'lower2', 'upper2']) # Relation to flow rate and Gas-liquid_ratio   
            @model.Constraint(model.nf, model.nl, model.ns, model.a25)   
            def a25_rule(model, nf, nl, ns, bound):
                if nl == 2:
                    return Constraint.Skip
                else:
                
                    LHS = model.delP[nl,ns] * model.k[nl,ns] ** 2   # in psi
                    big_M = 10 * (model.delP_up[nl]) * model.k_up[nl] ** 2 
                   
                    binary = model.b[nl,ns]
                   
                    if nl == 1:
                        RHS1 =  (1.25 + 0.24 * model.GLR[1]/(1-model.GLR[1])) * (sum(model.q[nf,nl,ns] for nf in model.nf)*1000) ** 2 #/ model.k[nl,ns] ** 2# Rawlins (2017)
                    if nl == 3:
                        RHS1 =  1 * (sum(model.q_s[nf,nl,ns] *1000 for nf in model.nf)) ** 2
                    RHS2 =  RHS1 
                    RHS3 = 0
                    return bigM_relaxation(LHS, RHS1, RHS2, RHS3, big_M, binary, bound) 
                
        if model.option == 2:  # Rawlins (2017)
            model.a25b = Set(initialize=['lower1', 'upper1']) # Relation to flow rate and Gas-liquid_ratio   
            @model.Constraint(model.nf, model.nl, model.ns, model.a25b)   
            def a25b_rule(model, nf, nl, ns, bound):
                if nl == 2:
                    return Constraint.Skip
                else: # Scaling for q_sumf added

                    term1 = sum(model.log_delP[nl,ns,nr1,nr2] for nr1 in model.nr1 for nr2 in model.nr2) # in psi
                    big_M = 10 * log10(model.delP_ub[nl,0,model.nseg-1])
                    if nl == 1:
                        binary = model.b[nl,ns]
                    if nl == 3:
                        binary = model.b_f1[nf,nl,ns]

                    if nl == 1:
                        term2 =  ( log10((1.25 + 0.24 * model.GLR[1])/(1-model.GLR[1]))#sum(model.log_G[nl,ns,nr1,nr2] - log10(model.G_sf1[nl,nr1]) * model.b_log_G[nl,ns,nr1,nr2] for nr1 in model.nr1 for nr2 in model.nr2) 
                                + 2 * sum(model.log_q_sumf[nl,ns,nr1,nr2] + (- log10(model.q_sumf_sf1[nl,nr1]) + log10(1000) ) * model.b_log_q_sumf[nl,ns,nr1,nr2] for nr1 in model.nr1 for nr2 in model.nr2)  
                                                        
                                - 2 * sum(model.log_k[nl,ns,nr1,nr2] - log10(model.k_sf1[nl,nr1]) * model.b_log_k[nl,ns,nr1,nr2] for nr1 in model.nr1 for nr2 in model.nr2) 
                                + sum(log10(model.delP_sf1[nl,nr1]) * model.b_log_delP[nl,ns,nr1,nr2] for nr1 in model.nr1 for nr2 in model.nr2)
                                )
                    if nl == 3:
                        term2 =  (log10((1))#sum(model.log_G[nl,ns,nr1,nr2] - log10(model.G_sf1[nl,nr1]) * model.b_log_G[nl,ns,nr1,nr2] for nr1 in model.nr1 for nr2 in model.nr2) 
                                + 2 * sum(model.log_q_s[nf,nl,ns,nr1,nr2] + (- log10(model.q_s_sf1[nf,nl,nr1]) + log10(1000) ) * model.b_log_q_s[nf,nl,ns,nr1,nr2] for nr1 in model.nr1 for nr2 in model.nr2)  
                                                        
                                - 2 * sum(model.log_k[nl,ns,nr1,nr2] - log10(model.k_sf1[nl,nr1]) * model.b_log_k[nl,ns,nr1,nr2] for nr1 in model.nr1 for nr2 in model.nr2) 
                                + sum(log10(model.delP_sf1[nl,nr1]) * model.b_log_delP[nl,ns,nr1,nr2] for nr1 in model.nr1 for nr2 in model.nr2)
                                )

                    LHS = term1 - term2
                return bigM_relaxation2(LHS, big_M, binary, bound)
            

  
    # ----------------------------------------------------------------------
    # d50
    # ----------------------------------------------------------------------

    enable = 1
    if enable == 1:
        model.a6_l1 = Set(initialize=['lower1', 'upper1', 'lower2', 'upper2']) # Definition constraint   
        @model.Constraint(model.nf, model.nl, model.ns, model.a6_l1)   
        def a6_l1_rule(model, nf, nl, ns, bound):
            if nf <= 2 and (nl ==1 or nl == 3):
                LHS = model.d50[nf,nl,ns]
                big_M =  10 * model.d50_up[nf,nl]
                binary = model.b_f1[nf,nl,ns]
                RHS1 =  model.d50_low[nf,nl]
                RHS2 = model.d50_up[nf,nl]  
                RHS3 =  0
            else:
                LHS = model.d50[nf,nl,ns]
                big_M =  10 * model.d50_up[nf,nl]
                binary = model.b_f1[nf,nl,ns]
                RHS1 =  model.d50_low[nf,nl]
                RHS2 = model.d50_low[nf,nl]
                RHS3 =  0
            
            return bigM_relaxation(LHS, RHS1, RHS2, RHS3, big_M, binary, bound)
        
        model.a6_l3 = Set(initialize=['lower1', 'upper1', 'lower2', 'upper2']) # Definition constraint   
        @model.Constraint(model.nf, model.nl, model.ns, model.a6_l3)   
        def a6_l3_rule(model, nf, nl, ns, bound):
            if nl == 1 and nf == 2:
                LHS = model.d50[nf,nl,ns]
                big_M =  10 * model.d50_up[nf,nl]
                binary = model.b_f1[nf,nl,ns]
                RHS1 =   model.d50[nf-1,nl,ns]
                RHS2 =  model.d50[nf-1,nl,ns]
                RHS3 =  0
            
                return bigM_relaxation(LHS, RHS1, RHS2, RHS3, big_M, binary, bound)
            else:
                return Constraint.Skip
            
        if model.option == 1 :
            model.a6 = Set(initialize=['lower1', 'upper1', 'lower2', 'upper2']) # Equality constraint  
            @model.Constraint(model.nf, model.nl, model.ns, model.a6)   
            def a6_rule(model, nf, nl, ns, bound):
                if (nl == 1 or nl == 3) and nf <= 2:                  
                    term1 =  model.D[nl,ns] ** 0.66 
                    # if nl == 1:
                    #     term2 = model.rho_m_s[nl,ns] ** 0.5 #model.rho_m_s[nl,ns] ** - 0.5
                    #     term3 = model.mu_m[nl,ns] ** 0.5


                    if nl == 1:
                        term2 = (model.rho_s - (model.rho[1] * (1-model.WC[1]-model.GLR[1]) + model.rho[2] * model.WC[1] + model.rho[3]*model.GLR[1])) ** 0.5 #model.rho_m_s[nl,ns] ** - 0.5
                        term3 = ((model.mu[1] * (1-model.WC[1]-model.GLR[1]) + model.mu[2] * model.WC[1] + model.mu[3]*model.GLR[1])) ** 0.5

                    if nl ==3:
                        term2 = (model.rho_s - model.rho[nf]) ** 0.5 #model.rho_m_s[nl,ns] ** - 0.5
                        term3 = model.mu[nf] ** 0.5

                    term4 = model.delP[nl,ns] ** 0.281#model.delP[nl,ns] ** - 0.281

                    constant = 5.27 * (1.65*1000) ** 0.5 * 1.91 
                    
                    LHS = model.d50[nf,nl,ns] * term2 * term4
                    big_M =  10 * model.d50_up[nf,nl] *  (model.rho_s - model.rho[nf]) * model.delP_up[nl]
                    binary = model.b_f1[nf,nl,ns]
                    RHS1 =  constant * term1  * term3 #* term4 * term2
                    RHS2 = RHS1  
                    RHS3 = 0
            
                    return bigM_relaxation(LHS, RHS1, RHS2, RHS3, big_M, binary, bound)
              
                else:
                    return Constraint.Skip
                
            
            
            
        if model.option ==2:
            model.a6_l2 = Set(initialize=['lower1', 'upper1']) # Equality constraint  
            @model.Constraint(model.nf,model.nl, model.ns, model.a6_l2)   
            def a6_l2_rule(model,nf, nl, ns, bound):
                if (nl == 1 or nl == 3) and nf <=2: 
                    if nl ==3:
                        D_term =  sum(model.log_D[nl,ns,nr1,nr2] -log10(model.D_sf1[nl,nr1]) * model.b_log_D[nl,ns,nr1,nr2] for nr1 in model.nr1 for nr2 in model.nr2) 
                    if nl == 1:
                        D_term =  sum(model.log_D[nl,ns,nr1,nr2] -log10(model.D_sf1[nl,nr1]) * model.b_log_D[nl,ns,nr1,nr2] for nr1 in model.nr1 for nr2 in model.nr2) 

                    term1 =  0.66 * D_term # sum(model.log_D[nl,ns,nr1,nr2] - log10(model.D_sf1[nl,nr1]) * model.b_log_D[nl,ns,nr1,nr2] for nr1 in model.nr1 for nr2 in model.nr2) 
                    # if nl == 1:
                    #         term2 = -0.5 * sum(model.log_rho_m_s[nl,ns,nr1,nr2] - log10(model.rho_m_s_sf1[nl,nr1]) * model.b_log_rho_m_s[nl,ns,nr1,nr2] for nr1 in model.nr1 for nr2 in model.nr2) 

                    #         term3 = 0.5 * sum(model.log_mu_m[nl,ns,nr1,nr2] - log10(model.mu_m_sf1[nl,nr1]) * model.b_log_mu_m[nl,ns,nr1,nr2] for nr1 in model.nr1 for nr2 in model.nr2) 
                    if nl == 1:
                        term2 =-0.5 *log10(model.rho_s - (model.rho[1] * (1-model.WC[1]-model.GLR[1]) + model.rho[2] * model.WC[1] + model.rho[3]*model.GLR[1])) #model.rho_m_s[nl,ns] ** - 0.5
                        term3 = 0.5*log10((model.mu[1] * (1-model.WC[1]-model.GLR[1]) + model.mu[2] * model.WC[1] + model.mu[3]*model.GLR[1]))

                    
                    if nl == 3:
                        term2 = - 0.5 * log10(model.rho_s - model.rho[nf] ) #model.rho_m_s[nl,ns] ** - 0.5
                        term3 = 0.5 * log10(model.mu[nf])


                    term4 = - 0.281 * sum(model.log_delP[nl,ns,nr1,nr2] - log10(model.delP_sf1[nl,nr1]) * model.b_log_delP[nl,ns,nr1,nr2] for nr1 in model.nr1 for nr2 in model.nr2) 


                    constant = log10(5.27 * (1.65 * 1000) ** 0.5 * 1.91 )
                    
                    term5 = sum(model.log_d50[nf,nl,ns,nr1,nr2] - log10(model.d50_sf1[nf,nl,nr1]) * model.b_log_d50[nf,nl,ns,nr1,nr2] for nr1 in model.nr1 for nr2 in model.nr2) 

                    big_M =  10 * log10(model.d50_ub[nf,nl,0,model.nseg-1])
                    binary = model.b_f1[nf,nl,ns]
                    LHS =  term5- (constant + term1  + term3 + term4 + term2)
                  
                    return bigM_relaxation2(LHS, big_M, binary, bound)
            
                else:
                    return Constraint.Skip

         
            
            index_specs = [
                IndexSpec("nf", model.nf),
                IndexSpec("nl", model.nl),
                IndexSpec("ns", model.ns),
                IndexSpec("nr1", model.nr1),
                IndexSpec("nr2", model.nr2),
            ]
            
            add_log_reformulation_constraints(
                model=model,
                reform_block=model.reform,
                reformulation_specs=[IndexSpec("nf", model.nf),IndexSpec("nl", model.nl)],
                index_specs=index_specs,
                v_name="d50",
                binary_control=model.b_f1
            )

    # ----------------------------------------------------------------------
    # d2
    # ----------------------------------------------------------------------

    enable = 1
    if enable == 1 :
        model.a1_l1 = Set(initialize=['lower1', 'upper1', 'lower2', 'upper2']) # Definition constraint   
        @model.Constraint(model.nf, model.nl, model.ns, model.a1_l1)   
        def a1_l1_rule(model, nf, nl, ns, bound):
            LHS = model.d2[nf,nl,ns]
            big_M =  10 * model.d2_up[nf,nl]
            binary = model.b_f1[nf,nl,ns]

            if nl == 2 and nf <= 2:            
                RHS1 =  model.d2_low[nf,nl]
                RHS2 = model.d2_up[nf,nl]  
               
            elif nf<= 2:               
                RHS1 =  0.18 * model.d50[nf,nl,ns]
                RHS2 = 0.18 * model.d50[nf,nl,ns]
               
            else:
                
                RHS1 =  model.d2_low[nf,nl]
                RHS2 = model.d2_low[nf,nl]
            RHS3 =  0
            
            return bigM_relaxation(LHS, RHS1, RHS2, RHS3, big_M, binary, bound)
        
 
        if model.option == 1 :
            model.a1 = Set(initialize=['lower1', 'upper1', 'lower2', 'upper2']) # Equality constraint  
            @model.Constraint(model.nf, model.nl, model.ns, model.a1)   
            def a1_rule(model, nf, nl, ns, bound):
                if nl ==2 and nf <= 2:                  
 
                    constant1 = (2650 - model.rho_f[nf]) *9.81 / 18 / (model.mu_f[nf] * 10 ** -3)
                    constant2 =  10 ** -6

                    term1 = model.H_f[nf,nl,ns] * 0.0254  
                    term2 = term1 /(-log(0.02) * model.tau[nf,nl,ns] * 60) / constant1
                    term = term2 ** 0.5 / constant2
                    
                    LHS = model.d2[nf,nl,ns] 
                    big_M =  10 * model.d2_up[nf,nl] 
                    binary = model.b_f1[nf,nl,ns]
                    RHS1 = term
                    RHS2 = RHS1  
                    RHS3 = 0
            
                    return bigM_relaxation(LHS, RHS1, RHS2, RHS3, big_M, binary, bound)
              
                else:
                    return Constraint.Skip
                
            
            
            
        if model.option ==2:
            model.a1_l2 = Set(initialize=['lower1', 'upper1']) # Equality constraint  
            @model.Constraint(model.nf,model.nl, model.ns, model.a1_l2)   
            def a1_l2_rule(model,nf, nl, ns, bound):
                if (nl == 2 ) and nf <=2: 
                    constant1 = (2650 - model.rho_f[nf]) *9.81 / 18 / (model.mu_f[nf] * 10 ** -3)
                    constant2 =  10 ** -6

                    term1 =  log10(0.0254) +sum(model.log_H_f[nf,nl,ns,nr1,nr2] - log10(model.H_f_sf1[nf,nl,nr1]) * model.b_log_H_f[nf,nl,ns,nr1,nr2] for nr1 in model.nr1 for nr2 in model.nr2) 
                    #model.H_f[nf,nl,ns] * 0.0254  
                    term2 =  term1 - log10(-log(0.02)*60) - log10(constant1) - sum(model.log_tau[nf,nl,ns,nr1,nr2] - log10(model.tau_sf1[nf,nl,nr1]) * model.b_log_tau[nf,nl,ns,nr1,nr2] for nr1 in model.nr1 for nr2 in model.nr2)
                    #term1 /(-log(0.5) * model.tau[nf,nl,ns] * 60) / constant1
                    term = 0.5 * term2 - log10(constant2) + sum(log10(model.d2_sf1[nf,nl,nr1]) * model.b_log_d2[nf,nl,ns,nr1,nr2] for nr1 in model.nr1 for nr2 in model.nr2)
                    #term2 ** 0.5 / constant2

                    LHS_term1 = sum(model.log_d2[nf,nl,ns,nr1,nr2] for nr1 in model.nr1 for nr2 in model.nr2) 
                    LHS_term2 = term

                    #
                    big_M =  10 * log10(model.d2_ub[nf,nl,0,model.nseg-1])
                    binary = model.b_f1[nf,nl,ns]
                    LHS =  LHS_term1 - LHS_term2 
                  
                    return bigM_relaxation2(LHS, big_M, binary, bound)
            
                else:
                    return Constraint.Skip

         
            
            index_specs = [
                IndexSpec("nf", model.nf),
                IndexSpec("nl", model.nl),
                IndexSpec("ns", model.ns),
                IndexSpec("nr1", model.nr1),
                IndexSpec("nr2", model.nr2),
            ]
            
            add_log_reformulation_constraints(
                model=model,
                reform_block=model.reform,
                reformulation_specs=[IndexSpec("nf", model.nf),IndexSpec("nl", model.nl)],
                index_specs=index_specs,
                v_name="d2",
                binary_control=model.b_f1
            )
                   
    # ----------------------------------------------------------------------
    # d98
    # ----------------------------------------------------------------------

    enable = 1
    if enable == 1:
        model.a1b_l1 = Set(initialize=['lower1', 'upper1', 'lower2', 'upper2']) # Definition constraint   
        @model.Constraint(model.nf, model.nl, model.ns, model.a1b_l1)   
        def a1b_l1_rule(model, nf, nl, ns, bound):
            LHS = model.d98[nf,nl,ns]
            big_M =  10 * model.d98_up[nf,nl]
            binary = model.b_f1[nf,nl,ns]

            if nl == 2 and nf <= 2:            
                RHS1 =  model.d98_low[nf,nl]
                RHS2 = model.d98_up[nf,nl]  
               
            elif nf<= 2:               
                RHS1 =  1.97 * model.d50[nf,nl,ns]
                RHS2 = 1.97 * model.d50[nf,nl,ns]
               
            else:
                
                RHS1 =  model.d98_low[nf,nl]
                RHS2 = model.d98_low[nf,nl]
            RHS3 =  0
            
            return bigM_relaxation(LHS, RHS1, RHS2, RHS3, big_M, binary, bound)
        
 
        if model.option == 1 :
            model.a1b = Set(initialize=['lower1', 'upper1', 'lower2', 'upper2']) # Equality constraint  
            @model.Constraint(model.nf, model.nl, model.ns, model.a1b)   
            def a1b_rule(model, nf, nl, ns, bound):
                if nl ==2 and nf <= 2:                  
 
                    constant1 = (2650 - model.rho_f[nf]) *9.81 / 18 / (model.mu_f[nf] * 10 ** -3)
                    constant2 =  10 ** -6

                    term1 = model.H_f[nf,nl,ns] * 0.0254  
                    term2 = term1 /(-log(0.98) * model.tau[nf,nl,ns] * 60) / constant1
                    term = term2 ** 0.5 / constant2
                    
                    LHS = model.d98[nf,nl,ns] 
                    big_M =  10 *  model.d98_up[nf,nl] 
                    binary = model.b_f1[nf,nl,ns]
                    RHS1 = term 
                    RHS2 = RHS1  
                    RHS3 = 0
            
                    return bigM_relaxation(LHS, RHS1, RHS2, RHS3, big_M, binary, bound)
              
                else:
                    return Constraint.Skip
                
            
            
            
        if model.option ==2:
            model.a1b_l2 = Set(initialize=['lower1', 'upper1']) # Equality constraint  
            @model.Constraint(model.nf,model.nl, model.ns, model.a1b_l2)   
            def a1b_l2_rule(model,nf, nl, ns, bound):
                if (nl == 2 ) and nf <=2: 
                    constant1 = (2650 - model.rho_f[nf]) *9.81 / 18 / (model.mu_f[nf] * 10 ** -3)
                    constant2 =  10 ** -6

                    term1 =  log10(0.0254) +sum(model.log_H_f[nf,nl,ns,nr1,nr2] - log10(model.H_f_sf1[nf,nl,nr1]) * model.b_log_H_f[nf,nl,ns,nr1,nr2] for nr1 in model.nr1 for nr2 in model.nr2) 
                    #model.H_f[nf,nl,ns] * 0.0254  
                    term2 =  term1 - log10(-log(0.98)*60) - log10(constant1) - sum(model.log_tau[nf,nl,ns,nr1,nr2] - log10(model.tau_sf1[nf,nl,nr1]) * model.b_log_tau[nf,nl,ns,nr1,nr2] for nr1 in model.nr1 for nr2 in model.nr2)
                    #term1 /(-log(0.5) * model.tau[nf,nl,ns] * 60) / constant1
                    term = 0.5 * term2 - log10(constant2) + sum(log10(model.d98_sf1[nf,nl,nr1]) * model.b_log_d98[nf,nl,ns,nr1,nr2] for nr1 in model.nr1 for nr2 in model.nr2)
                    #term2 ** 0.5 / constant2

                    LHS_term1 = sum(model.log_d98[nf,nl,ns,nr1,nr2] for nr1 in model.nr1 for nr2 in model.nr2) 
                    LHS_term2 = term

                    #
                    big_M =  10 * log10(model.d98_ub[nf,nl,0,model.nseg-1])
                    binary = model.b_f1[nf,nl,ns]
                    LHS =  LHS_term1 - LHS_term2 
                  
                    return bigM_relaxation2(LHS, big_M, binary, bound)
            
                else:
                    return Constraint.Skip

         
            
            index_specs = [
                IndexSpec("nf", model.nf),
                IndexSpec("nl", model.nl),
                IndexSpec("ns", model.ns),
                IndexSpec("nr1", model.nr1),
                IndexSpec("nr2", model.nr2),
            ]
            
            add_log_reformulation_constraints(
                model=model,
                reform_block=model.reform,
                reformulation_specs=[IndexSpec("nf", model.nf),IndexSpec("nl", model.nl)],
                index_specs=index_specs,
                v_name="d98",
                binary_control=model.b_f1
            )
               
    
    # ----------------------------------------------------------------------
    # Separation extent
    # ----------------------------------------------------------------------

    # ----------------------------------------------------------------------
    # Fs estimation 
    # ----------------------------------------------------------------------

    enable = 1
    if enable == 1: 

        # Conditions
        enable = 1
        if enable == 1:      
            
            model.a31 = Set(initialize=['lower1', 'upper1', 'lower2', 'upper2']) # Binaries for enforcing bounds on separation extent for diferent ranges of particles sizes  
            @model.Constraint(model.np, model.nf, model.nl, model.ns, model.a31)    
            def a31_rule(model, np, nf, nl, ns, bound):

                LHS = model.b_np1_f[np,nf,nl,ns] + model.b_np2_f[np,nf,nl,ns] +model.b_np3_f[np,nf,nl,ns] + model.b_np4_f[np,nf,nl,ns]
                big_M = 10
                binary = model.b_f1[nf,nl,ns]
                RHS1 = 1
                RHS2 = RHS1
                RHS3 = 0
                return bigM_relaxation(LHS, RHS1, RHS2, RHS3, big_M, binary, bound)
                        
           
            @model.Constraint(model.np,model.nf, model.nl, model.ns)    
            def a31b_rule(model, np, nf, nl, ns):
                if nf <= 2:
                    return  model.dp[np]  <=  10 * model.d98_up[nf,nl] * (1-model.b_np2_f[np,nf,nl,ns]) + model.d98[nf,nl,ns]  #1.97 * model.d50[nf,nl,ns]  
                else:
                    return Constraint.Skip
           
                    
            @model.Constraint(model.np,model.nf, model.nl, model.ns)    
            def a31c_rule(model, np, nf, nl, ns):
                if nf <= 2:
                    return  model.dp[np]>=  - 10 * model.d2_up[nf,nl] * (1-model.b_np2_f[np,nf,nl,ns]) +  model.d2[nf,nl,ns] #0.18 * model.d50[nf,nl,ns] 
                else:
                    return Constraint.Skip
                
            @model.Constraint(model.np,model.nf, model.nl, model.ns)    
            def a31d_rule(model, np,nf, nl, ns):
                if nf <= 2:
                    return  model.dp[np] <=  10 * model.d2_up[nf,nl] * (1-model.b_np1_f[np,nf,nl,ns]) + model.d2[nf,nl,ns]  #0.18 * model.d50[nf,nl,ns]  


                else:
                    return Constraint.Skip
                
            @model.Constraint(model.np,model.nf, model.nl, model.ns)    
            def a31e_rule(model, np,nf, nl, ns):
                if nf <= 2:
                    return  model.dp[np]  >=  - 10 * model.d98_up[nf,nl] * (1-model.b_np3_f[np,nf,nl,ns]) + model.d98[nf,nl,ns] #1.97 * model.d50[nf,nl,ns] 
                else:
                    return Constraint.Skip
           
            enable = 1
            if enable == 1:
                @model.Constraint(model.np, model.nf, model.nl, model.ns)    
                def a31j_rule(model, np, nf, nl, ns):
                    return  model.Fc[np,nf,nl,ns]  >=  - 10 * (1- model.b_np4_f[np,nf,nl,ns]) + 0
                
                @model.Constraint(model.np, model.nf, model.nl, model.ns)    
                def a31k_rule(model, np, nf, nl, ns):
                    return  model.Fc[np,nf,nl,ns]  <=    10 * (1- model.b_np4_f[np,nf,nl,ns]) + 0

                model.a37c2 = Set(initialize=['lower1', 'upper1', 'lower2', 'upper2']) # Results      
                @model.Constraint(model.np, model.nf, model.nl, model.ns, model.a37c2)    
                def a37c2_rule(model, np, nf, nl, ns, bound):

                    LHS = model.Fc[np,nf,nl,ns]
                    big_M = 10
                    binary = model.b_np1_f[np,nf,nl,ns] + model.b_np2_f[np,nf,nl,ns] + model.b_np3_f[np,nf,nl,ns]
                    RHS1 = (1-(model.Fs1[np,nf,nl,ns] + model.Fs2[np,nf,nl,ns] + model.Fs3[np,nf,nl,ns]))
                    RHS2 = RHS1
                    RHS3 = 0
                    return bigM_relaxation(LHS, RHS1, RHS2, RHS3, big_M, binary, bound)
                

            model.a37c = Set(initialize=['lower1', 'upper1', 'lower2', 'upper2']) # Separation performance     
            @model.Constraint(model.np, model.nf, model.nl, model.ns, model.a37c)    
            def a37c_rule(model, np, nf, nl, ns, bound):

                LHS = model.Fs[np,nf,nl,ns]
                big_M = 10
                binary = model.b_np1_f[np,nf,nl,ns] + model.b_np2_f[np,nf,nl,ns] + model.b_np3_f[np,nf,nl,ns]
                RHS1 = model.Fs1[np,nf,nl,ns] + model.Fs2[np,nf,nl,ns] + model.Fs3[np,nf,nl,ns]
                RHS2 = RHS1
                RHS3 = 0
                return bigM_relaxation(LHS, RHS1, RHS2, RHS3, big_M, binary, bound)
            
            model.a37d = Set(initialize=['lower1', 'upper1', 'lower2', 'upper2']) # Separation performance     
            @model.Constraint(model.np, model.nf, model.nl, model.ns, model.a37d)    
            def a37d_rule(model, np, nf, nl, ns, bound):
                if nl ==1 and nf == 2:
                    LHS = model.Fs[np,nf,nl,ns]
                    big_M = 10
                    binary = model.b_np1_f[np,nf,nl,ns] + model.b_np2_f[np,nf,nl,ns] + model.b_np3_f[np,nf,nl,ns]
                    RHS1 = model.Fs[np,nf-1,nl,ns]
                    RHS2 = RHS1
                    RHS3 = 0
                    return bigM_relaxation(LHS, RHS1, RHS2, RHS3, big_M, binary, bound)
                else:
                    return Constraint.Skip
                
          
            
           
            
            model.a37c_l4 = Set(initialize=['lower1', 'upper1', 'lower2', 'upper2']) # Separation performance     
            @model.Constraint(model.np, model.nf, model.nl, model.ns, model.a37c_l4)    
            def a37c_l4_rule(model, np, nf, nl, ns, bound):

                LHS = model.Fs2[np,nf,nl,ns]
                big_M = 10
                binary = model.b_np2_f[np,nf,nl,ns]
                RHS1 = 0.02
                RHS2 = 0.98
                RHS3 = 0
                return bigM_relaxation(LHS, RHS1, RHS2, RHS3, big_M, binary, bound)
            

            model.a37c_l2 = Set(initialize=['lower1', 'upper1', 'lower2', 'upper2']) # No separation    
            @model.Constraint(model.np, model.nf, model.nl, model.ns, model.a37c_l2)    
            def a37c_l2_rule(model, np, nf, nl, ns, bound):

                LHS = model.Fs1[np,nf,nl,ns]
                big_M = 10
                binary = model.b_np1_f[np,nf,nl,ns]
                RHS1 = 0
                RHS2 = RHS1
                RHS3 = 0
                return bigM_relaxation(LHS, RHS1, RHS2, RHS3, big_M, binary, bound)
            
            model.a37c_l3 = Set(initialize=['lower1', 'upper1', 'lower2', 'upper2']) # Full separation    
            @model.Constraint(model.np, model.nf, model.nl, model.ns, model.a37c_l3)    
            def a37c_l3_rule(model, np, nf, nl, ns, bound):

                LHS = model.Fs3[np,nf,nl,ns]
                big_M = 10
                binary = model.b_np3_f[np,nf,nl,ns]
                RHS1 = 1
                RHS2 = RHS1
                RHS3 = 0
                return bigM_relaxation(LHS, RHS1, RHS2, RHS3, big_M, binary, bound)
            
           
            enable = 1
            if enable == 1:

                @model.Constraint(model.np, model.nf, model.nl, model.ns)    
                def a31h_rule(model, np, nf, nl, ns):
                    return  model.mp_d[np,nf,nl,ns]  >=  - 10 * model.mp_up[np,nf,nl]* (1-model.b_np4_f[np,nf,nl,ns]) + 0
                
                @model.Constraint(model.np, model.nf, model.nl, model.ns)    
                def a31i_rule(model, np, nf, nl, ns):
                    return  model.mp_d[np,nf,nl,ns]  <=    10 * model.mp_up[np,nf,nl]* (1-model.b_np4_f[np,nf,nl,ns]) + model.mp_low[np,nf,nl]

                @model.Constraint(model.np, model.nf, model.nl, model.ns)    
                def a31h2_rule(model, np, nf, nl, ns):
                    return  model.mp_d[np,nf,nl,ns]  >=  - 10 * model.mp_up[np,nf,nl]* (1-(model.b_np1_f[np,nf,nl,ns] + model.b_np2_f[np,nf,nl,ns] +model.b_np3_f[np,nf,nl,ns])) + model.mp_low[np,nf,nl]
                
                @model.Constraint(model.np, model.nf, model.nl, model.ns)    
                def a31i2_rule(model, np, nf, nl, ns):
                    return  model.mp_d[np,nf,nl,ns]  <=    10 * model.mp_up[np,nf,nl]* (1-(model.b_np1_f[np,nf,nl,ns] + model.b_np2_f[np,nf,nl,ns] +model.b_np3_f[np,nf,nl,ns])) + model.mp_up[np,nf,nl]



                model.a37c_l22 = Set(initialize=['lower1', 'upper1', 'lower2', 'upper2']) # Separation performance     
                @model.Constraint(model.np, model.nf, model.nl, model.ns, model.a37c_l22)    
                def a37c_l22_rule(model, np, nf, nl, ns, bound):

                    LHS = model.mc1[np,nf,nl,ns]
                    big_M = 10 * model.mp_up[np,nf,nl]
                    binary = model.b_np1_f[np,nf,nl,ns]
                    RHS1 = (1 - 0) * model.mp[np,nf,nl,ns]
                    RHS2 = RHS1
                    RHS3 = 0
                    return bigM_relaxation(LHS, RHS1, RHS2, RHS3, big_M, binary, bound)
                
                model.a37c_l32 = Set(initialize=['lower1', 'upper1', 'lower2', 'upper2']) # Separation performance     
                @model.Constraint(model.np, model.nf, model.nl, model.ns, model.a37c_l32)    
                def a37c_l32_rule(model, np, nf, nl, ns, bound):

                    LHS = model.mc3[np,nf,nl,ns]
                    big_M = 10 * model.mp_up[np,nf,nl]
                    binary = model.b_np3_f[np,nf,nl,ns]
                    RHS1 = (0) * model.mp[np,nf,nl,ns]
                    RHS2 = RHS1
                    RHS3 = 0
                    return bigM_relaxation(LHS, RHS1, RHS2, RHS3, big_M, binary, bound)
                    
                        
        # Separation extent expression
        enable = 1
        if enable == 1: 

            model.a37_l2b = Set(initialize=['lower1', 'upper1', 'lower2', 'upper2']) # Definition constriant      
            @model.Constraint(model.np, model.nf, model.nl, model.ns, model.a37_l2b)    
            def a37_l2b_rule(model, np, nf, nl, ns, bound):                      
                # term 11 = exp(model.alpha[nl,ns] * model.dp_by_d50[np,nf,nl,ns])
                # log(term11) = model.alpha[nl,ns] * model.dp_by_d50[np,nf,nl,ns]
                # log(term11) = term12 / ln(10)


                LHS = model.Fs2_term11[np,nf,nl,ns] 
                big_M = 10 * model.Fs2_term11_up[np,nf,nl]
                binary =model.b_np2_f[np,nf,nl,ns]
                
                RHS1 = model.Fs2_term11_low[np,nf,nl]
                if nf == 3:
                    RHS2 = model.Fs2_term11_low[np,nf,nl]
                else:
                    RHS2 = model.Fs2_term11_up[np,nf,nl]
                
                RHS3 = 0
                return bigM_relaxation(LHS, RHS1, RHS2, RHS3, big_M, binary, bound)
            
            model.a37_l1b = Set(initialize=['lower1', 'upper1', 'lower2', 'upper2']) # Definition constriant   
            @model.Constraint(model.np, model.nf, model.nl, model.ns, model.a37_l1b)    
            def a37_l1b_rule(model, np, nf, nl, ns, bound):

                LHS = model.Fs2_term12[np,nf,nl,ns]
                big_M = 10 * model.Fs2_term12_up[np,nf,nl]
                binary = model.b_np2_f[np,nf,nl,ns]
                RHS1 = model.Fs2_term12_low[np,nf,nl]
                if nf == 3:
                    RHS2 = model.Fs2_term12_low[np,nf,nl]
                else:
                    RHS2 = model.Fs2_term12_up[np,nf,nl]
                RHS3 = 0
                
                return bigM_relaxation(LHS, RHS1, RHS2, RHS3, big_M, binary, bound)
            
            model.a37_l5 = Set(initialize=['lower1', 'upper1', 'lower2', 'upper2']) # Expression equality constraints   
            @model.Constraint(model.np, model.nf, model.nl, model.ns, model.a37_l5)    
            def a37_l5_rule(model, np, nf, nl, ns, bound):
                if (nl == 2):

                    return Constraint.Skip
                else:
                    # term2 = exp(model.alpha[nl,ns] * dp/d50 ) + exp(model.alpha[nl,ns] ) -2

                    LHS = model.Fs2_term2[np,nf,nl,ns]
                    big_M =  10*model.Fs2_term2_up[np,nf,nl]
                    binary = model.b_np2_f[np,nf,nl,ns]
                    RHS1 = model.Fs2_term11[np,nf,nl,ns] + exp(model.alpha) - 2
                    RHS2 = RHS1
                    RHS3 = 0
                return bigM_relaxation(LHS, RHS1, RHS2, RHS3, big_M, binary, bound)
        
            model.a37_l5b = Set(initialize=['lower1', 'upper1', 'lower2', 'upper2']) # Definition constriant   
            @model.Constraint(model.np, model.nf, model.nl, model.ns, model.a37_l5b)    
            def a37_l5b_rule(model, np, nf, nl, ns, bound):
                LHS = model.Fs2_term2[np,nf,nl,ns]
                big_M = 10 * model.Fs2_term2_up[np,nf,nl]
                binary = model.b_np2_f[np,nf,nl,ns]
                RHS1 = model.Fs2_term2_low[np,nf,nl]
                if nl == 2:
                    RHS2 = model.Fs2_term2_low[np,nf,nl]
                else:
                    RHS2 = model.Fs2_term2_up[np,nf,nl]
                RHS3 = 0
                return bigM_relaxation(LHS, RHS1, RHS2, RHS3, big_M, binary, bound)
            
            model.a37_l3 = Set(initialize=['lower1', 'upper1', 'lower2', 'upper2']) # Expression equality constraints   
            @model.Constraint(model.np, model.nf, model.nl, model.ns, model.a37_l3)    
            def a37_l3_rule(model, np, nf, nl, ns, bound):
                if (nl == 2):

                    return Constraint.Skip
                else:
                    # term1 = exp(model.alpha[nl,ns] * model.dp_by_d50[np,nf,nl,ns]) - 1
                    LHS = model.Fs2_term1[np,nf,nl,ns]
                    big_M = 10 * model.Fs2_term1_up[np,nf,nl]
                    binary = model.b_np2_f[np,nf,nl,ns]
                    RHS1 = model.Fs2_term11[np,nf,nl,ns] - 1
                    RHS2 = RHS1
                    RHS3 = 0
                    return bigM_relaxation(LHS, RHS1, RHS2, RHS3, big_M, binary, bound)
        
            model.a37_l3b = Set(initialize=['lower1', 'upper1', 'lower2', 'upper2']) # Definition constriant   
            @model.Constraint(model.np, model.nf, model.nl, model.ns, model.a37_l3b)    
            def a37_l3b_rule(model, np, nf, nl, ns, bound):

                LHS = model.Fs2_term1[np,nf,nl,ns]
                big_M = 10 * model.Fs2_term1_up[np,nf,nl]
                binary = model.b_np2_f[np,nf,nl,ns]
                RHS1 = model.Fs2_term1_low[np,nf,nl]
                if nl == 2 or nf == 3:
                    RHS2 = model.Fs2_term1_low[np,nf,nl]
                else:
                    RHS2 = model.Fs2_term1_up[np,nf,nl]
                RHS3 = 0
                
                return bigM_relaxation(LHS, RHS1, RHS2, RHS3, big_M, binary, bound)
                        
                        
            

            if model.option == 1 :

                model.a37 = Set(initialize=['lower1', 'upper1', 'lower2', 'upper2']) # Separation performance     
                @model.Constraint(model.np, model.nf, model.nl, model.ns, model.a37)    
                def a37_rule(model, np, nf, nl, ns, bound):
                    if nf == 3:
                        return Constraint.Skip
                    elif (nl == 2): # Gas constriants are already blocked out by b_np2
                      
                        term3 = exp(-model.Fs2_term12[np,nf,nl,ns])

                        
                        LHS = model.Fs2[np,nf,nl,ns] #-log(model.Fs2[np,nf,nl,ns])
                        big_M = 10
                        binary = model.b_np2_f[np,nf,nl,ns]
                        RHS1 = term3
                        RHS2 = RHS1
                        RHS3 = 0
                      
                    else: 

                        # term1 = model.alpha * model.dp[np] / model.d50[nf,nl,ns]
                        # term2 = exp(term1)
                        # term3 = exp(model.alpha)
                        # term4 = term2 - 1
                        # term5 = term2 + term3 -2
                        # term6 = term4 / term5
                        
                    
                        LHS = model.Fs2[np,nf,nl,ns] * model.Fs2_term2[np,nf,nl,ns]
                        big_M = 10 * model.Fs2_term2_up[np,nf,nl]
                        binary = model.b_np2_f[np,nf,nl,ns]
                        RHS1 = model.Fs2_term1[np,nf,nl,ns] #/ model.Fs2_term2[np,nf,nl,ns]
                        RHS2 = RHS1
                        RHS3 = 0
                       
                    return bigM_relaxation(LHS, RHS1, RHS2, RHS3, big_M, binary, bound)

             
                
                @model.Constraint(model.np, model.nf, model.nl, model.ns)    
                def a37b_rule(model, np, nf, nl, ns):
                    if nf == 3:
                        return Constraint.Skip
                    elif nl == 1 or nl ==3:
                        return model.Fs2_term12[np,nf,nl,ns] * model.d50[nf,nl,ns] <= 10 * model.Fs2_term12_up[np,nf,nl] *model.d50_up[nf,nl] * (1-model.b_np2_f[np,nf,nl,ns]) + model.alpha * model.dp[np] # /model.d50[nf,nl,ns]
                    elif nl ==2:
                        #return Constraint.Skip
                        return model.Fs2_term12[np,nf,nl,ns] * model.tau[nf,nl,ns] * (model.v_dp[np,nf] ) <= 10 * model.Fs2_term12_up[np,nf,nl] * model.tau_up[nf,nl]* model.v_dp[np,nf]* (1-model.b_np2_f[np,nf,nl,ns]) + model.H_f[nf,nl,ns] * 0.0254    
                
                @model.Constraint(model.np, model.nf, model.nl, model.ns)    
                def a37b2_rule(model, np, nf, nl, ns):
                    if nf == 3:
                        return Constraint.Skip
                    elif nl == 1 or nl ==3:
                        return model.Fs2_term12[np,nf,nl,ns] * model.d50[nf,nl,ns]  >= -10 * model.Fs2_term12_up[np,nf,nl] *model.d50_up[nf,nl] *(1-model.b_np2_f[np,nf,nl,ns]) + model.alpha * model.dp[np]  #/model.d50[nf,nl,ns]
                    elif nl ==2:
                        #return Constraint.Skip
                        return model.Fs2_term12[np,nf,nl,ns] * model.tau[nf,nl,ns] * model.v_dp[np,nf] >= - 10 * model.Fs2_term12_up[np,nf,nl] * model.tau_up[nf,nl]*model.v_dp[np,nf]* (1-model.b_np2_f[np,nf,nl,ns]) + model.H_f[nf,nl,ns] * 0.0254     
                
                    
                @model.Constraint(model.np, model.nf, model.nl, model.ns)    
                def a37b3_rule(model, np, nf, nl, ns):
                    
                    if (nl == 1 or nl ==3) and nf <=2:
                        return (model.Fs2_term11[np,nf,nl,ns]) <= 10 * (model.Fs2_term11_up[np,nf,nl]) * (1-model.b_np2_f[np,nf,nl,ns]) + exp(model.Fs2_term12[np,nf,nl,ns])
                    else: 
                        return Constraint.Skip  
                        #return - log(model.Fs2_term11[np,nf,nl,ns]) <= 10 * log(model.Fs2_term11_up[np,nf,nl]) * (1-model.b_np2_f[np,nf,nl,ns]) + model.Fs2_term12[np,nf,nl,ns]

                    
                @model.Constraint(model.np, model.nf, model.nl, model.ns)    
                def a37b4_rule(model, np, nf, nl, ns):
              
                    if (nl == 1 or nl ==3) and nf <=2:
                        return (model.Fs2_term11[np,nf,nl,ns]) >= -10 * (model.Fs2_term11_up[np,nf,nl])* (1-model.b_np2_f[np,nf,nl,ns]) + exp(model.Fs2_term12[np,nf,nl,ns])
                    else: 
                        return Constraint.Skip  
                        #return - log(model.Fs2_term11[np,nf,nl,ns]) >= -10 * log(model.Fs2_term11_up[np,nf,nl]) * (1-model.b_np2_f[np,nf,nl,ns]) + model.Fs2_term12[np,nf,nl,ns]

                    
                @model.Constraint(model.np, model.nf, model.nl, model.ns)    
                def a37b5_rule(model, np, nf, nl, ns):
                 
                    if (nl == 1 or nl ==3) and nf <=2:
                        return model.Fs2_term1[np,nf,nl,ns] <= 10 * model.Fs2_term1_up[np,nf,nl] * (1-model.b_np2_f[np,nf,nl,ns]) + model.Fs2_term11[np,nf,nl,ns] -1 
                    else:
                        return Constraint.Skip
                @model.Constraint(model.np, model.nf, model.nl, model.ns)    
                def a37b6_rule(model, np, nf, nl, ns):
              
                    if (nl == 1 or nl ==3) and nf <=2:
                        return model.Fs2_term1[np,nf,nl,ns] >= -10 * model.Fs2_term1_up[np,nf,nl]* (1-model.b_np2_f[np,nf,nl,ns]) + model.Fs2_term11[np,nf,nl,ns] -1 
                    else:
                        return Constraint.Skip
                @model.Constraint(model.np, model.nf, model.nl, model.ns)    
                def a37b7_rule(model, np, nf, nl, ns):
     
                    if (nl == 1 or nl ==3) and nf <=2:
                        return model.Fs2_term2[np,nf,nl,ns] <= 10 * model.Fs2_term2_up[np,nf,nl] * (1-model.b_np2_f[np,nf,nl,ns]) + model.Fs2_term11[np,nf,nl,ns] + exp(model.alpha)-2 
                    else:
                        return Constraint.Skip
                @model.Constraint(model.np, model.nf, model.nl, model.ns)    
                def a37b8_rule(model, np, nf, nl, ns):
                   
                    if (nl == 1 or nl ==3) and nf <=2:
                        return model.Fs2_term2[np,nf,nl,ns] >= -10 * model.Fs2_term2_up[np,nf,nl]* (1-model.b_np2_f[np,nf,nl,ns]) + model.Fs2_term11[np,nf,nl,ns] + exp(model.alpha) -2
                    else:
                        return Constraint.Skip
                    
                  
                
            if model.option == 2:

                index_specs = [
                        IndexSpec("np", model.np),
                        IndexSpec("nf", model.nf),
                        IndexSpec("nl", model.nl),
                        IndexSpec("ns", model.ns),
                        IndexSpec("nr1", model.nr1),
                        IndexSpec("nr2", model.nr2),
                    ]
                    
                add_log_reformulation_constraints(
                    model=model,
                    reform_block=model.reform,
                    reformulation_specs=[IndexSpec("np", model.np),IndexSpec("nf", model.nf),IndexSpec("nl", model.nl)],
                    index_specs=index_specs,
                    v_name="Fs2",
                    binary_control=model.b_np2_f
                )

                model.a37b2_l1 = Set(initialize=['lower1', 'upper1']) # Separation performance     
                @model.Constraint(model.np, model.nf, model.nl, model.ns, model.a37b2_l1)    
                def a37b2_l1_rule(model, np, nf, nl, ns, bound):
                    if nf == 3:
                        return Constraint.Skip
                    elif (nl == 2):
                        #term3 = exp(-model.Fs2_term12[np,nf,nl,ns])

                        term1 = sum(model.log_Fs2[np,nf,nl,ns,nr1,nr2] -log10(model.Fs2_sf1[np,nf,nl,nr1]) * model.b_log_Fs2[np,nf,nl,ns,nr1,nr2]  for nr1 in model.nr1 for nr2 in model.nr2) 

                        big_M = 100 * log10(model.Fs2_ub[np,nf,nl,0,model.nseg-1])
                        binary = model.b_np2_f[np,nf,nl,ns]
                        term2 = ( -1/ log(10) * sum(model.Fs2_term12_r[np,nf,nl,ns,nr1,nr2]/model.Fs2_term12_sf1[np,nf,nl,nr1]  for nr1 in model.nr1 for nr2 in model.nr2) 
                                
                                )
                        LHS = term1 - term2 
                    else:
                        
                        #term1 = model.log_Fs2[np,nf,nl,ns]
                        term1 = sum(model.log_Fs2[np,nf,nl,ns,nr1,nr2]  for nr1 in model.nr1 for nr2 in model.nr2) 

                        big_M = 100 * log10(model.Fs2_ub[np,nf,nl,0,model.nseg-1])
                        binary = model.b_np2_f[np,nf,nl,ns]
                        term2 = (sum(model.log_Fs2_term1[np,nf,nl,ns,nr1,nr2] - log10(model.Fs2_term1_sf1[np,nf,nl,nr1]) * model.b_log_Fs2_term1[np,nf,nl,ns,nr1,nr2] for nr1 in model.nr1 for nr2 in model.nr2) 
                                - sum(model.log_Fs2_term2[np,nf,nl,ns,nr1,nr2] - log10(model.Fs2_term2_sf1[np,nf,nl,nr1]) * model.b_log_Fs2_term2[np,nf,nl,ns,nr1,nr2] for nr1 in model.nr1 for nr2 in model.nr2) 
                                + sum(log10(model.Fs2_sf1[np,nf,nl,nr1]) * model.b_log_Fs2[np,nf,nl,ns,nr1,nr2] for nr1 in model.nr1 for nr2 in model.nr2) )
                        LHS = term1 - term2 
                    return bigM_relaxation2(LHS, big_M, binary, bound)
                
                
                

                
                enable = 1 # term12 = model.alpha[nl,ns] * model.dp_by_d50[np,nf,nl,ns]
                if enable == 1:

                    index_specs = [
                        IndexSpec("np", model.np),
                        IndexSpec("nf", model.nf),
                        IndexSpec("nl", model.nl),
                        IndexSpec("ns", model.ns),
                        IndexSpec("nr1", model.nr1),
                        IndexSpec("nr2", model.nr2),
                    ]
                    
                    add_log_reformulation_constraints(
                        model=model,
                        reform_block=model.reform,
                        reformulation_specs=[IndexSpec("np", model.np),IndexSpec("nf", model.nf),IndexSpec("nl", model.nl)],
                        index_specs=index_specs,
                        v_name="Fs2_term12",
                        binary_control=model.b_np2_f
                    )

                    model.a37_l1 = Set(initialize=['lower1', 'upper1']) # Expression equality constraints  
                    @model.Constraint(model.np, model.nf, model.nl, model.ns, model.a37_l1)    
                    def a37_l1_rule(model, np, nf, nl, ns, bound):
                        if nf == 3:
                            return Constraint.Skip
                        elif (nl == 2):
                            #return Constraint.Skip
                        # model.Fs2_term12[np,nf,nl,ns] * model.tau[nf,nl,ns] * (model.v_dp[np,nf] ) <= 10 * model.Fs2_term12_up[np,nf,nl] * model.tau_up[nf,nl]* model.v_dp[np,nf]* (1-model.b_np2_f[np,nf,nl,ns]) + model.H_f[nf,nl,ns] * 0.0254    

                            term1 = sum(model.log_Fs2_term12[np,nf,nl,ns,nr1,nr2]  for nr1 in model.nr1 for nr2 in model.nr2) 

                            big_M = 100 * log10(model.Fs2_term12_ub[np,nf,nl,0,model.nseg-1])
                            binary = model.b_np2_f[np,nf,nl,ns]
                            term2 = ( log10(0.0254) - log10(model.v_dp[np,nf])
                            + sum(model.log_H_f[nf,nl,ns,nr1,nr2] - log10(model.H_f_sf1[nf,nl,nr1]) * model.b_log_H_f[nf,nl,ns,nr1,nr2] for nr1 in model.nr1 for nr2 in model.nr2) 
                                    - sum(model.log_tau[nf,nl,ns,nr1,nr2] - log10(model.tau_sf1[nf,nl,nr1]) * model.b_log_tau[nf,nl,ns,nr1,nr2] for nr1 in model.nr1 for nr2 in model.nr2) 
                                    + sum(log10(model.Fs2_term12_sf1[np,nf,nl,nr1]) * model.b_log_Fs2_term12[np,nf,nl,ns,nr1,nr2] for nr1 in model.nr1 for nr2 in model.nr2) )
                            LHS = term1 - term2
                        else:
                            # term12 = model.alpha[nl,ns] * model.dp_by_d50[np,nf,nl,ns]
                            # log(term12) = log(model.alpha[nl,ns]) + log(model.dp_by_d50[np,nf,nl,ns])
                            term1 = sum(model.log_Fs2_term12[np,nf,nl,ns,nr1,nr2] - log10(model.Fs2_term12_sf1[np,nf,nl,nr1]) * model.b_log_Fs2_term12[np,nf,nl,ns,nr1,nr2] for nr1 in model.nr1 for nr2 in model.nr2) 
                
                            big_M = 10 * log10(model.Fs2_term12_ub[np,nf,nl,0,model.nseg-1])
                            binary = model.b_np2_f[np,nf,nl,ns]
                            term2 = ( log10(model.alpha) * model.b[nl,ns]
                                     + log10(model.dp[np]) * model.b[nl,ns]
                                     - sum(model.log_d50[nf,nl,ns,nr1,nr2] - log10(model.d50_sf1[nf,nl,nr1]) * model.b_log_d50[nf,nl,ns,nr1,nr2] for nr1 in model.nr1 for nr2 in model.nr2) 
                            )
                            LHS = term1 - term2
                        return bigM_relaxation2(LHS, big_M, binary, bound)
                    
                    
                                       
                enable = 1 # term 11 = exp(model.alpha[nl,ns] * model.dp_by_d50[np,nf,nl,ns])
                if enable == 1:

                    index_specs = [
                        IndexSpec("np", model.np),
                        IndexSpec("nf", model.nf),
                        IndexSpec("nl", model.nl),
                        IndexSpec("ns", model.ns),
                        IndexSpec("nr1", model.nr1),
                        IndexSpec("nr2", model.nr2),
                    ]
                    
                    add_log_reformulation_constraints(
                        model=model,
                        reform_block=model.reform,
                        reformulation_specs=[IndexSpec("np", model.np),IndexSpec("nf", model.nf),IndexSpec("nl", model.nl)],
                        index_specs=index_specs,
                        v_name="Fs2_term11",
                        binary_control=model.b_np2_f
                    )

                    model.a37_l2 = Set(initialize=['lower1', 'upper1']) # Expression equality constraints     
                    @model.Constraint(model.np, model.nf, model.nl, model.ns, model.a37_l2)    
                    def a37_l2_rule(model, np, nf, nl, ns, bound):
                        if (nl == 2) or nf == 3:
                            return Constraint.Skip
                        else:
                            # term 11 = exp(model.alpha[nl,ns] * model.dp_by_d50[np,nf,nl,ns])
                            # log(term11) = model.alpha[nl,ns] * model.dp_by_d50[np,nf,nl,ns]
                            # log(term11) = term12 / ln(10)
                            term1 = sum(model.log_Fs2_term11[np,nf,nl,ns,nr1,nr2] for nr1 in model.nr1 for nr2 in model.nr2)
                            big_M = 10 * log10(model.Fs2_term11_ub[np,nf,nl,0,model.nseg-1])
                            binary = model.b_np2_f[np,nf,nl,ns]
                            term2 = (model.Fs2_term12[np,nf,nl,ns] / log(10)
                                    + sum(log10(model.Fs2_term11_sf1[np,nf,nl,nr1]) * model.b_log_Fs2_term11[np,nf,nl,ns,nr1,nr2] for nr1 in model.nr1 for nr2 in model.nr2) 
                                 )
                            LHS = term1 - term2
           
                            return bigM_relaxation2(LHS,  big_M, binary, bound)
                        
                
                     
                enable = 1 # term1 = exp(model.alpha[nl,ns] * model.dp_by_d50[np,nf,nl,ns]) - 1
                if enable == 1:

                    index_specs = [
                        IndexSpec("np", model.np),
                        IndexSpec("nf", model.nf),
                        IndexSpec("nl", model.nl),
                        IndexSpec("ns", model.ns),
                        IndexSpec("nr1", model.nr1),
                        IndexSpec("nr2", model.nr2),
                    ]
                    
                    add_log_reformulation_constraints(
                        model=model,
                        reform_block=model.reform,
                        reformulation_specs=[IndexSpec("np", model.np),IndexSpec("nf", model.nf),IndexSpec("nl", model.nl)],
                        index_specs=index_specs,
                        v_name="Fs2_term1",
                        binary_control=model.b_np2_f
                    )

                    
                
               
                enable = 1 # term2 = term 11 + term21 - 2
                if enable == 1:

                    index_specs = [
                        IndexSpec("np", model.np),
                        IndexSpec("nf", model.nf),
                        IndexSpec("nl", model.nl),
                        IndexSpec("ns", model.ns),
                        IndexSpec("nr1", model.nr1),
                        IndexSpec("nr2", model.nr2),
                    ]
                    
                    add_log_reformulation_constraints(
                        model=model,
                        reform_block=model.reform,
                        reformulation_specs=[IndexSpec("np", model.np),IndexSpec("nf", model.nf),IndexSpec("nl", model.nl)],
                        index_specs=index_specs,
                        v_name="Fs2_term2",
                        binary_control=model.b_np2_f
                    )

                    
            
                   
   
    # ----------------------------------------------------------------------
    # mc - amount of sand carried
    # ----------------------------------------------------------------------
    enable = 1
    if enable == 1:  
        model.a38_4 = Set(initialize=['lower1', 'upper1', 'lower2', 'upper2']) # Separation performance     
        @model.Constraint(model.np, model.nf, model.nl, model.ns, model.a38_4)    
        def a38_4_rule(model, np, nf, nl, ns, bound):               
            
            LHS = model.b_e_f[np,nf,nl,ns]
            big_M = 10 
            binary =  model.b_f1[nf,nl,ns]
            if nl == 2 and nf == 2:
                RHS1 = model.b_np2_f[np,nf-1,nl,ns] + model.b_np3_f[np,nf-1,nl,ns]
            else:
                RHS1 = 0
            RHS2 = RHS1
            RHS3 = 0
            return bigM_relaxation(LHS, RHS1, RHS2, RHS3, big_M, binary, bound)
        
        model.a38_0 = Set(initialize=['lower1', 'upper1', 'lower2', 'upper2']) # Separation performance     
        @model.Constraint(model.np, model.nf, model.nl, model.ns, model.a38_0)    
        def a38_0_rule(model, np, nf, nl, ns, bound):               

            LHS = model.me[np,nf,nl,ns]
            big_M = 10 * model.me_up[np,nf,nl]
            binary =  model.b_e_f[np,nf,nl,ns]
            RHS1 = model.me_low[np,nf,nl]
            RHS2 = model.me_up[np,nf,nl]
            RHS3 = 0
            return bigM_relaxation(LHS, RHS1, RHS2, RHS3, big_M, binary, bound)
        
        
        
        model.a38_02 = Set(initialize=['lower1', 'upper1', 'lower2', 'upper2']) # Separation performance     
        @model.Constraint(model.np, model.nf, model.nl, model.ns, model.a38_02)    
        def a38_02_rule(model, np, nf, nl, ns, bound):               

            LHS = model.mpT[np,nf,nl,ns]
            big_M = 10 * model.me_up[np,nf,nl]
            binary =  model.b_p1[np,nf,nl,ns]
            if nf<=2:
                RHS1 = model.mp[np,nf,nl,ns] + model.me[np,nf,nl,ns] 
            else:
                RHS1 = 0
            RHS2 = RHS1
            RHS3 = 0
            return bigM_relaxation(LHS, RHS1, RHS2, RHS3, big_M, binary, bound)
        
        
        model.a38l = Set(initialize=['lower1', 'upper1', 'lower2', 'upper2']) # Separation performance     
        @model.Constraint(model.np, model.nf, model.nl, model.ns, model.a38l)    
        def a38l_rule(model, np, nf, nl, ns, bound):
            

            #if (nl == 1 or nl == 3) or (nl == 2 and nf == 1):
                
            LHS = model.mc[np,nf,nl,ns]
            big_M = 10 * model.mp_up[np,nf,nl]
            binary = model.b_np1_f[np,nf,nl,ns] + model.b_np2_f[np,nf,nl,ns] + model.b_np3_f[np,nf,nl,ns]
            RHS1 = model.mc1[np,nf,nl,ns] + model.mc2[np,nf,nl,ns] + model.mc3[np,nf,nl,ns]  
            RHS2 = RHS1
            RHS3 = 0
            return bigM_relaxation(LHS, RHS1, RHS2, RHS3, big_M, binary, bound)
            
        

        if model.option == 1: # or model.option ==2:
            model.a38_03 = Set(initialize=['lower1', 'upper1', 'lower2', 'upper2']) # Separation performance     
            @model.Constraint(model.np, model.nf, model.nl, model.ns, model.a38_03)    
            def a38_03_rule(model, np, nf, nl, ns, bound):               
                if nl == 2 and nf == 2:
                    LHS = model.me[np,nf,nl,ns]
                    big_M = 10 * model.me_up[np,nf,nl]
                    binary =  model.b_e_f[np,nf,nl,ns]
                    RHS1 = model.Fs23[np,nf-1,nl,ns] * model.mp[np,nf-1,nl,ns]
                    RHS2 = RHS1
                    RHS3 = 0
                    return bigM_relaxation(LHS, RHS1, RHS2, RHS3, big_M, binary, bound)
                else:
                    return Constraint.Skip 
            
            model.a38 = Set(initialize=['lower1', 'upper1', 'lower2', 'upper2']) # Separation performance     
            @model.Constraint(model.np, model.nf, model.nl, model.ns, model.a38)    
            def a38_rule(model, np, nf, nl, ns, bound):               
                if nf<=2: 
                    LHS = model.mc2[np,nf,nl,ns]
                    big_M = 10 * model.mp_up[np,nf,nl]
                    binary =  model.b_np2_f[np,nf,nl,ns]
                    RHS1 = model.Fc2[np,nf,nl,ns] * model.mpT[np,nf,nl,ns] 
                        
                    RHS2 = RHS1
                    RHS3 = 0
                    return bigM_relaxation(LHS, RHS1, RHS2, RHS3, big_M, binary, bound)
                else:
                    return Constraint.Skip 
                   

        if model.option == 2:
            model.a41_l2 = Set(initialize=['lower1', 'upper1', 'lower2', 'upper2']) # Particle size with the highest impact on erosion extent
            @model.Constraint( model.np,model.nf,model.nl, model.ns, model.a41_l2)    
            def a41_l2_rule(model,np,nf, nl, ns, bound):
            
                LHS = model.mp[np,nf,nl,ns]
                big_M = 10 * model.mp_up[np,nf,nl]
                binary = model.b_p1[np,nf,nl,ns]
                RHS1 = model.mp_low[np,nf,nl]
                RHS2 = model.mp_up[np,nf,nl]
                RHS3 = 0
                return bigM_relaxation(LHS, RHS1, RHS2, RHS3, big_M, binary, bound)
        
            
            
            model.a38_l1 = Set(initialize=['lower1', 'upper1']) # Separation performance     
            @model.Constraint(model.np, model.nf, model.nl, model.ns, model.a38_l1)    
            def a38_l1_rule(model, np, nf, nl, ns, bound):
                if nf<=2: 
                    term1 = sum(model.log_mc2[np,nf,nl,ns,nr1,nr2]  for nr1 in model.nr1 for nr2 in model.nr2) 

                    big_M = 10 * log10(model.mc2_ub[np,nf,nl,0,model.nseg-1])
                    binary = model.b_np2_f[np,nf,nl,ns]
                    
                    term2 = (sum(model.log_Fc2[np,nf,nl,ns,nr1,nr2] - log10(model.Fc2_sf1[np,nf,nl,nr1]) * model.b_log_Fc2[np,nf,nl,ns,nr1,nr2] for nr1 in model.nr1 for nr2 in model.nr2) 
                            + sum(model.log_mpT[np,nf,nl,ns,nr1,nr2] - log10(model.mpT_sf1[np,nf,nl,nr1]) * model.b_log_mpT[np,nf,nl,ns,nr1,nr2] for nr1 in model.nr1 for nr2 in model.nr2) 
                            + sum(log10(model.mc2_sf1[np,nf,nl,nr1]) * model.b_log_mc2[np,nf,nl,ns,nr1,nr2] for nr1 in model.nr1 for nr2 in model.nr2) 
                            )
                    LHS = term1 - term2 
                    return bigM_relaxation2(LHS,  big_M, binary, bound)
                else:
                    return Constraint.Skip
                
            model.a38_l2 = Set(initialize=['lower1', 'upper1']) # Separation performance     
            @model.Constraint(model.np, model.nf, model.nl, model.ns, model.a38_l2)    
            def a38_l2_rule(model, np, nf, nl, ns, bound):
                   
                if(nl == 2 and nf == 2):
                    term1 = sum(model.log_me[np,nf,nl,ns,nr1,nr2]  for nr1 in model.nr1 for nr2 in model.nr2) 

                    big_M = 10 * log10(model.me_ub[np,nf,nl,0,model.nseg-1])
                    binary = model.b_e_f[np,nf,nl,ns]
                    
                    term2 = (sum(model.log_Fs23[np,1,nl,ns,nr1,nr2] - log10(model.Fs23_sf1[np,1,nl,nr1]) * model.b_log_Fs23[np,1,nl,ns,nr1,nr2] for nr1 in model.nr1 for nr2 in model.nr2) 
                            + sum(model.log_mp[np,1,nl,ns,nr1,nr2] - log10(model.mp_sf1[np,1,nl,nr1]) * model.b_log_mp[np,1,nl,ns,nr1,nr2] for nr1 in model.nr1 for nr2 in model.nr2) 
                            + sum(log10(model.me_sf1[np,nf,nl,nr1]) * model.b_log_me[np,nf,nl,ns,nr1,nr2] for nr1 in model.nr1 for nr2 in model.nr2) 
                            )
                    LHS = term1 - term2
                    return bigM_relaxation2(LHS,  big_M, binary, bound)
                else:
                    return Constraint.Skip
                

            index_specs = [
                        IndexSpec("np", model.np),
                        IndexSpec("nf", model.nf),
                        IndexSpec("nl", model.nl),
                        IndexSpec("ns", model.ns),
                        IndexSpec("nr1", model.nr1),
                        IndexSpec("nr2", model.nr2),
                    ]
            

            add_log_reformulation_constraints(
                model=model,
                reform_block=model.reform,
                reformulation_specs=[IndexSpec("np", model.np),IndexSpec("nf", model.nf),IndexSpec("nl", model.nl)],
                index_specs=index_specs,
                v_name="Fc2",
                binary_control=model.b_np2_f
            )

            add_log_reformulation_constraints(
                model=model,
                reform_block=model.reform,
                reformulation_specs=[IndexSpec("np", model.np),IndexSpec("nf", model.nf),IndexSpec("nl", model.nl)],
                index_specs=index_specs,
                v_name="Fs23",
                binary_control=model.b_e_f2
            )


            add_log_reformulation_constraints(
                model=model,
                reform_block=model.reform,
                reformulation_specs=[IndexSpec("np", model.np),IndexSpec("nf", model.nf),IndexSpec("nl", model.nl)],
                index_specs=index_specs,
                v_name="mc2",
                binary_control=model.b_np2_f
            )

            add_log_reformulation_constraints(
                model=model,
                reform_block=model.reform,
                reformulation_specs=[IndexSpec("np", model.np),IndexSpec("nf", model.nf),IndexSpec("nl", model.nl)],
                index_specs=index_specs,
                v_name="mpT",
                binary_control=model.b_p1
            )

            add_log_reformulation_constraints(
                model=model,
                reform_block=model.reform,
                reformulation_specs=[IndexSpec("np", model.np),IndexSpec("nf", model.nf),IndexSpec("nl", model.nl)],
                index_specs=index_specs,
                v_name="me",
                binary_control=model.b_e_f
            )

            add_log_reformulation_constraints(
                model=model,
                reform_block=model.reform,
                reformulation_specs=[IndexSpec("np", model.np),IndexSpec("nf", model.nf),IndexSpec("nl", model.nl)],
                index_specs=index_specs,
                v_name="mp",
                binary_control=model.b_p1
            )

            

        model.a37c_l42 = Set(initialize=['lower1', 'upper1', 'lower2', 'upper2']) # Separation performance     
        @model.Constraint(model.np, model.nf, model.nl, model.ns, model.a37c_l42)    
        def a37c_l42_rule(model, np, nf, nl, ns, bound):

            LHS = model.mc2[np,nf,nl,ns]
            big_M = 10 * model.mc2_up[np,nf,nl]
            binary = model.b_np2_f[np,nf,nl,ns]
            RHS1 = model.mc2_low[np,nf,nl]
            RHS2 = model.mc2_up[np,nf,nl]
            RHS3 = 0
            return bigM_relaxation(LHS, RHS1, RHS2, RHS3, big_M, binary, bound)
        
         
            
        model.a37c_l42b = Set(initialize=['lower1', 'upper1', 'lower2', 'upper2']) # Separation performance     
        @model.Constraint(model.np, model.nf, model.nl, model.ns, model.a37c_l42b)    
        def a37c_l42b_rule(model, np, nf, nl, ns, bound):

            LHS = model.Fc2[np,nf,nl,ns]
            big_M = 10 * model.Fc2_up[np,nf,nl]
            binary = model.b_np2_f[np,nf,nl,ns]
            RHS1 = model.Fc2_low[np,nf,nl] 
            RHS2 = model.Fc2_up[np,nf,nl] 
            RHS3 = 0
            return bigM_relaxation(LHS, RHS1, RHS2, RHS3, big_M, binary, bound)
        
        model.a37c_l42bc = Set(initialize=['lower1', 'upper1', 'lower2', 'upper2']) # Separation performance     
        @model.Constraint(model.np, model.nf, model.nl, model.ns, model.a37c_l42bc)    
        def a37c_l42bc_rule(model, np, nf, nl, ns, bound):

            LHS = model.Fs23[np,nf,nl,ns]
            big_M = 10 
            binary = model.b_e_f2[np,nf,nl,ns]
            RHS1 = model.Fs2[np,nf,nl,ns] +  model.Fs3[np,nf,nl,ns]
            RHS2 = RHS1 
            RHS3 = 0
            return bigM_relaxation(LHS, RHS1, RHS2, RHS3, big_M, binary, bound)
        
        model.a37c2b = Set(initialize=['lower1', 'upper1', 'lower2', 'upper2']) # Separation performance     
        @model.Constraint(model.np, model.nf, model.nl, model.ns, model.a37c2b)    
        def a37c2b_rule(model, np, nf, nl, ns, bound):

            LHS = model.Fc2[np,nf,nl,ns]
            big_M = 10
            binary =  model.b_np2_f[np,nf,nl,ns]
            RHS1 = (1-(model.Fs2[np,nf,nl,ns] ))
            RHS2 = RHS1
            RHS3 = 0
            return bigM_relaxation(LHS, RHS1, RHS2, RHS3, big_M, binary, bound)
        

        model.a38_5 = Set(initialize=['lower1', 'upper1', 'lower2', 'upper2']) # Separation performance     
        @model.Constraint(model.np, model.nf, model.nl, model.ns, model.a38_5)    
        def a38_5_rule(model, np, nf, nl, ns, bound):               
            
            LHS = model.b_e_f2[np,nf,nl,ns]
            big_M = 10 
            binary = model.b_np2_f[np,nf,nl,ns] + model.b_np3_f[np,nf,nl,ns]         
            RHS1 =1
            RHS2 = RHS1
            RHS3 = 0
            return bigM_relaxation(LHS, RHS1, RHS2, RHS3, big_M, binary, bound)
        
        model.a50b = Set(initialize=['lower1', 'upper1', 'lower2', 'upper2']) # Separation performance     
        @model.Constraint(model.np, model.nf, model.nl, model.ns, model.ns2, model.a50b)    
        def a50b_rule(model, np, nf, nl, ns, ns2, bound):
            
            LHS = model.mc_o[np,nf,nl,ns]
            big_M = 10 * model.mp_up[np,nf,nl]
            binary = model.z_o[nf,nl,ns]
            RHS1 = model.mc[np,nf,nl,ns]   
            RHS2 = RHS1
            RHS3 = 0
            return bigM_relaxation(LHS, RHS1, RHS2, RHS3, big_M, binary, bound)

        
        @model.Constraint()    
        def a39_rule(model):
            constant1 = 2650 * 0.159
            constant2 = sum(model.vol_frac[np,nf,nw] * model.Q[nw] for nw in model.nw for np in model.np for nf in model.nf)
            constant = constant1 * constant2

            return model.Fc_T_1 == sum( model.mc_o[np,nf,nl,ns] for np in model.np for nf in model.nf for nl in model.nl for ns in model.ns)/ constant

        model.a39b = Set(initialize=['lower1', 'upper1', 'lower2', 'upper2']) # Separation performance     
        @model.Constraint( model.a39b)    
        def a39b_rule(model,  bound):
            
            LHS = model.Fc_T
            big_M = 10 
            binary =model.b_Fc_T
            RHS1 = 0.01
            RHS2 = RHS1
            RHS3 = model.Fc_T_1
            return bigM_relaxation(LHS, RHS1, RHS2, RHS3, big_M, binary, bound)

        @model.Constraint()    
        def a39c_rule(model):
            return model.Fc_T_1 <=   10 * (1-model.b_Fc_T) + 0.01

        
        
    # ----------------------------------------------------------------------
    # Erosion extent
    # ----------------------------------------------------------------------
    enable = 1
    if enable == 1:
        model.a32_l1 = Set(initialize=['lower1', 'upper1', 'lower2', 'upper2']) # Particle size with the highest impact on erosion extent
        @model.Constraint( model.nl, model.ns, model.a32_l1)    
        def a32_l1_rule(model, nl, ns, bound):
            
            LHS = model.erosion[nl,ns] 
            big_M = 10 * model.erosion_up[nl]
            binary = model.b[nl,ns]
            
            RHS1 = model.erosion_low[nl]
            if nl == 1 or nl ==3:
                RHS2 = model.erosion_up[nl]
            else:
                RHS2 = model.erosion_low[nl]
            RHS3 = 0
            return bigM_relaxation(LHS, RHS1, RHS2, RHS3, big_M, binary, bound)
    
        if model.option == 1 :
    
            model.a323 = Set(initialize=['lower1', 'upper1', 'lower2', 'upper2']) # Erosion extent (mm/year)
            @model.Constraint(model.nl, model.ns, model.a323)    
            def a323_rule(model, nl, ns, bound):
                if nl == 2:
                    # LHS = model.erosion[nl,ns] 
                    # big_M = 1000
                    # binary = model.b[nl,ns]
                    # RHS1 = 1 # in m/s
                    # RHS2 = 1
                    # RHS3 = 0
                    return Constraint.Skip
                else: 

                    constant11 = 3.14 / 4
                    constant21 = 0.0254 ** 2
                    constant01 = 0.159 / 24 / 3600
                    if nl == 1:

                        term11 = sum(model.q[nf,nl,ns] for nf in model.nf) * 1000 #factor added for thousand barrel to barrel conversion
                    if nl == 3:
                        term11 = sum(model.q_s[nf,nl,ns]  for nf in model.nf) * 1000

                    term21 = constant11 * constant21 * (0.16 * model.D[nl,ns]) ** 2 #Du/D =0.16 underflow diameter ratio

                    v = constant01 * term11 / term21 # in m/s
                   

                    constant1 = 6.154 * 10 ** -4 # Constant 
                    constant2 = (1 / 104) ** 2.35 # Reference velocity 
                    constant3 = (1 / 326) ** 0.19 # Reference particle diameter
                    constant4 =  365  # sand entering converted from kg/ day  to kg / year
                    constant5 = 10 ** 3 # conversion of m/year to mm/year
                    constant6 = 8000 #Density of material 316 stainless steel
                    constant7 =(sin(8 * math.pi / 180))**0.77 * (1 + 1.8 * (1 - sin(8 * math.pi / 180)))**1.36 #effect of impact angle
                    constant = constant1 * constant2 * constant3 * constant4 * constant5 / constant6 *constant7
                    

                    d1 = ((1-0.8)+0.8*0.16) #impact area estimated based on the two diameters in the frustum
                    d2 = ((1-1)+1*0.16)
                    ca = constant11 * constant21 * model.D[nl,ns] **2 *((d1)**2-(d2)**2)/sin(15/2 * math.pi / 180) #20 deg cone angle
                    term1 = v ** 2.35 # Velocity term
                    term2 = model.dp_avg[nl,ns] ** 0.19 # Particle diameter term
                    term3 = ca # surface area in m ** 2
                    term4 = model.ms[nl,ns] # Amount of sand entering (BPD) kg/day
                    if nl <=2:
                        term5 = 1
                    else:
                        term5 = model.N_s[nl,ns] # to split the amount of particle per liner

                    LHS = model.erosion[nl,ns]  * term3 * term5
                    big_M = 100 *constant11 * constant21 * model.D_up[nl] ** 2 * model.N_s_up[nl]
                    binary = model.b[nl,ns]
                    RHS1 = constant * term1 * term2 * term4 
                    RHS2 = RHS1
                    RHS3 = 0
                return bigM_relaxation(LHS, RHS1, RHS2, RHS3, big_M, binary, bound)
            
            
            
        if model.option == 2:

            index_specs = [
                IndexSpec("nl", model.nl),
                IndexSpec("ns", model.ns),
                IndexSpec("nr1", model.nr1),
                IndexSpec("nr2", model.nr2),
            ]
            
            
            add_log_reformulation_constraints(
                model=model,
                reform_block=model.reform,
                reformulation_specs=[IndexSpec("nl", model.nl)],
                index_specs=index_specs,
                v_name="erosion",
                binary_control=model.b
            )

            add_log_reformulation_constraints(
                model=model,
                reform_block=model.reform,
                reformulation_specs=[IndexSpec("nl", model.nl)],
                index_specs=index_specs,
                v_name="N_r",
                binary_control=model.b
            )
    
            model.a32 = Set(initialize=['lower1', 'upper1']) # Erosion extent (mm/year)
            @model.Constraint(model.nf, model.nl, model.ns, model.a32)    
            def a32_rule(model, nf, nl, ns, bound):
                if nl == 2:
                #     LHS = model.erosion[nl,ns] 
                #     big_M = 1000
                #     binary = model.b[nl,ns]
                #     RHS1 = 1 # in m/s
                #     RHS2 = 1
                #     RHS3 = 0
                    return Constraint.Skip
                else: 
                    if nl == 1:
                        binary = model.b[nl,ns]
                    if nl == 3:
                        binary = model.b_f1[nf,nl,ns]

                    constant11 = 3.14 / 4
                    constant21 = 0.0254 ** 2
                    constant01 = 0.159 / 24 / 3600
                    if nl == 1:
                        term11 = sum(model.log_q_sumf[nl,ns,nr1,nr2] - (log10(model.q_sumf_sf1[nl,nr1])- log10(1000)) * model.b_log_q_sumf[nl,ns,nr1,nr2] for nr1 in model.nr1 for nr2 in model.nr2) #factor added for thousand barrel to barrel conversion
                    if nl == 3:
                        term11 = sum(model.log_q_s[nf,nl,ns,nr1,nr2] - (log10(model.q_s_sf1[nf,nl,nr1]) - log10(1000)) * model.b_log_q_s[nf,nl,ns,nr1,nr2] for nr1 in model.nr1 for nr2 in model.nr2)  #factor added for thousand barrel to barrel conversion
                    
                   
                    D_term =  sum(model.log_D[nl,ns,nr1,nr2] -log10(model.D_sf1[nl,nr1]) * model.b_log_D[nl,ns,nr1,nr2] for nr1 in model.nr1 for nr2 in model.nr2) 


                    term21 = log10(constant11 * constant21)+2*log10(0.16)  + 2 * D_term #sum((model.log_D[nl,ns,nr1,nr2] - log10(model.D_sf1[nl,nr1]) * model.b_log_D[nl,ns,nr1,nr2]) for nr1 in model.nr1 for nr2 in model.nr2)

                    v = (log10(constant01)  + term11 - term21) # in m/s

                    constant1 = 6.154 * 10 ** -4 # Constant 
                    constant2 = (1 / 104) ** 2.35 # Reference velocity 
                    constant3 = (1 / 326) ** 0.19 # Reference particle diameter
                    constant4 =  365  # sand entering converted from kg/ day  to kg / year
                    constant5 = 10 ** 3 # conversion of m/year to mm/year
                    constant6 = 8000 #Density of material 316 stainless steel
                    constant7 =(sin(8 * math.pi / 180))**0.77 * (1 + 1.8 * (1 - sin(8 * math.pi / 180)))**1.36 #effect of impact angle
                    constant = constant1 * constant2 * constant3 * constant4 * constant5 / constant6 *constant7

                    d1 = ((1-0.8)+0.8*0.16) #impact area estimated based on the two diameters in the frustum
                    d2 = ((1-1)+1*0.16)
                    ca = log10(constant11 * constant21)+2* D_term+ log10(((d1)**2-(d2)**2)/sin(15/2 * math.pi / 180)) #20 deg cone angle


                    term1 = 2.35 * v #** 2.35 # Velocity term
                    term2 = 0.19 * sum((model.log_dp_avg[nl,ns,nr1,nr2] - log10(model.dp_avg_sf1[nl,nr1]) * model.b_log_dp_avg[nl,ns,nr1,nr2]) for nr1 in model.nr1 for nr2 in model.nr2) #** 0.19 # Particle diameter term
                    term3 = ca # Cross-sectional area in m ** 2
                    term4 = sum((model.log_ms[nl,ns,nr1,nr2] - log10(model.ms_sf1[nl,nr1]) * model.b_log_ms[nl,ns,nr1,nr2]) for nr1 in model.nr1 for nr2 in model.nr2) # Amount of sand entering (BPD)
                    if nl <=2:
                        term5 = log10(1)  #1
                    else:
                        N_s_term =sum(model.log_N_s[nl,ns,nr1,nr2] - log10(model.N_s_sf1[nl,nr1]) * model.b_log_N_s[nl,ns,nr1,nr2] for nr1 in model.nr1 for nr2 in model.nr2)

                        term5 = N_s_term #sum((model.log_N_s[nl,ns,nr1,nr2] - log10(model.N_s_sf1[nl,nr1]) * model.b_log_N_s[nl,ns,nr1,nr2]) for nr1 in model.nr1 for nr2 in model.nr2)
                    LHS1 = sum((model.log_erosion[nl,ns,nr1,nr2] - log10(model.erosion_sf1[nl,nr1]) * model.b_log_erosion[nl,ns,nr1,nr2]) for nr1 in model.nr1 for nr2 in model.nr2)
                    big_M = 10 * log10(model.erosion_ub[nl,0,model.nseg-1])
                    
                    RHS1 = log10(constant)  + term1 + term2 - term3 + term4 - term5
                    LHS = LHS1 -RHS1
                    return bigM_relaxation2(LHS, big_M, binary, bound)
                
            

    # ----------------------------------------------------------------------
    # dp_avg for erosion extent
    # ----------------------------------------------------------------------

    enable = 1
    if enable == 1:
        model.a41_l1 = Set(initialize=['lower1', 'upper1', 'lower2', 'upper2']) # Particle size with the highest impact on erosion extent
        @model.Constraint( model.nl, model.ns, model.a41_l1)    
        def a41_l1_rule(model, nl, ns, bound):
          
            LHS = model.dp_avg[nl,ns] 
            big_M = 10 * model.dp_avg_up[nl]
            binary = model.b_h1[nl,ns]
            RHS1 = model.dp_avg_low[nl]
            RHS2 = model.dp_avg_up[nl]
            RHS3 = 0
            return bigM_relaxation(LHS, RHS1, RHS2, RHS3, big_M, binary, bound)
        
       
               
        model.a41_l4 = Set(initialize=['lower1', 'upper1', 'lower2', 'upper2']) # Particle size with the highest impact on erosion extent
        @model.Constraint( model.np,model.nf,model.nl, model.ns, model.a41_l4)    
        def a41_l4_rule(model,np,nf, nl, ns, bound):
            
            LHS = model.frac_p[np,nf,nl,ns]
            big_M = 10 
            binary = model.b_e_f2[np,nf,nl,ns]
            RHS1 = model.frac_p_low[np,nf,nl]
            if (nl == 2 and nf == 2) or (nl ==1 and nf <=2) or (nl ==3 and nf <= 2):
                RHS2 = model.frac_p_up[np,nf,nl]
            else:
                RHS2 = model.frac_p_low[np,nf,nl]
            RHS3 = 0
            return bigM_relaxation(LHS, RHS1, RHS2, RHS3, big_M, binary, bound)
        
       
        @model.Constraint(model.nl, model.ns)    
        def a41_l4b_rule(model, nl, ns):
            if nl == 1 or nl ==3:
          
                return sum(model.frac_p[np,2,nl,ns] + model.frac_p[np,1,nl,ns] for np in model.np ) >= - 10 * (1-model.b_h1[nl,ns]) + 1
            if nl ==2:
                return sum(model.frac_p[np,2,nl,ns] for np in model.np ) >= - 10 * (1-model.b_h1[nl,ns]) + 1
        
        @model.Constraint(model.nl, model.ns)    
        def a41_l4c_rule(model, nl, ns):
            if nl == 1 or nl ==3:
                return sum(model.frac_p[np,2,nl,ns] + model.frac_p[np,1,nl,ns] for np in model.np )  <= 10 * (1-model.b_h1[nl,ns]) + 1
            if nl ==2:
                return sum(model.frac_p[np,2,nl,ns] for np in model.np ) <= 10 * (1-model.b_h1[nl,ns]) + 1
           
        
       
        @model.Constraint( model.np,model.nf,model.nl, model.ns) # Enforcing presence of solids   
        def a41_l5_rule(model,np, nf,nl, ns):
            return model.b_p1[np,nf,nl,ns] <=  model.bp1[nl,ns]
        
       
        
        model.a41_l6 = Set(initialize=['lower1', 'upper1', 'lower2', 'upper2']) # Particle size with the highest impact on erosion extent
        @model.Constraint( model.np,model.nf,model.nl, model.ns, model.a41_l6)    
        def a41_l6_rule(model,np,nf, nl, ns, bound):
          
            LHS = model.b_p1[np,nf,nl,ns] #+ model.b_p2[np,nf,nl,ns]
            big_M = 10 
            binary =  model.b_np1_f[np,nf,nl,ns] + model.b_np2_f[np,nf,nl,ns] + model.b_np3_f[np,nf,nl,ns]
            RHS1 = 1
            RHS2 = RHS1
            RHS3 = 0
            return bigM_relaxation(LHS, RHS1, RHS2, RHS3, big_M, binary, bound)
        
       
        model.a41_l7 = Set(initialize=['lower1', 'upper1', 'lower2', 'upper2']) # Particle size with the highest impact on erosion extent
        @model.Constraint( model.nf, model.nl, model.ns, model.a41_l7)    
        def a41_l7_rule(model, nf, nl, ns, bound):
          
            LHS = model.dp_avg[nl,ns]
            big_M = 10 *  model.dp_avg_up[nl]
            binary = model.b_h1[nl,ns]
            if nl == 1 or nl ==3:
                RHS1 = sum((model.frac_p[np,2,nl,ns] + model.frac_p[np,1,nl,ns])*model.dp[np] for np in model.np ) 
            if nl ==2:
                RHS1 = sum(model.frac_p[np,2,nl,ns] *model.dp[np] for np in model.np )
            RHS2 = RHS1
            RHS3 = 0
            return bigM_relaxation(LHS, RHS1, RHS2, RHS3, big_M, binary, bound)
        
        
        if model.option == 1 :
            model.a41 = Set(initialize=['lower1', 'upper1', 'lower2', 'upper2']) # Particle size with the highest impact on erosion extent
            @model.Constraint( model.np,model.nf,model.nl, model.ns, model.a41)    
            def a41_rule(model, np,nf, nl, ns, bound):
                if (nl == 2 and nf == 2) or (nl ==1 and nf <=2) or (nl ==3 and nf <= 2):
               
                    LHS = model.frac_p[np,nf,nl,ns] *  model.ms[nl,ns] #sum(model.mp[np,nf,nl,ns] for np in model.np for nf in model.nf)
                    big_M = 10 * model.mp_sumfp_up[nl]
                    binary = model.b_e_f2[np,nf,nl,ns]
                    RHS1 =model.ms_p[np,nf,nl,ns] 
                    RHS2 = RHS1
                    RHS3 = 0
                    return bigM_relaxation(LHS, RHS1, RHS2, RHS3, big_M, binary, bound)
                else:
                    return  Constraint.Skip
                
        if model.option == 2:

            model.a27_l8 = Set(initialize=['lower1', 'upper1'])   #Equality constraint
            @model.Constraint(model.np,model.nf, model.nl, model.ns, model.a27_l8)   
            def a27_l8_rule(model, np, nf, nl, ns, bound):
                if (nl == 2 and nf == 2) or (nl ==1 and nf <=2) or (nl ==3 and nf <= 2):
                
                    term1 = sum(model.log_frac_p[np,nf,nl,ns,nr1,nr2] - log10(model.frac_p_sf1[np,nf,nl,nr1])  * model.b_log_frac_p[np,nf,nl,ns,nr1,nr2] for nr1 in model.nr1 for nr2 in model.nr2)
                    term2 =  (sum((model.log_ms_p[np,nf,nl,ns,nr1,nr2] - log10(model.ms_p_sf1[np,nf,nl,nr1])  * model.b_log_ms_p[np,nf,nl,ns,nr1,nr2]) for nr1 in model.nr1 for nr2 in model.nr2)
                    -sum(model.log_ms[nl,ns,nr1,nr2] - (log10(model.ms_sf1[nl,nr1]) * model.b_log_ms[nl,ns,nr1,nr2]) for nr1 in model.nr1 for nr2 in model.nr2)
                    )
                    big_M = 10 
                    binary = model.b_e_f2[np,nf,nl,ns]  

                    LHS = term1 - term2                
                    return bigM_relaxation2(LHS,  big_M, binary, bound)  
                else:
                    return  Constraint.Skip
                
            index_specs = [
                        
            IndexSpec("nl", model.nl),
            IndexSpec("ns", model.ns),
            IndexSpec("nr1", model.nr1),
            IndexSpec("nr2", model.nr2),
        ]
                    
            add_log_reformulation_constraints(
                model=model,
                reform_block=model.reform,
                reformulation_specs=[IndexSpec("nl", model.nl)],
                index_specs=index_specs,
                v_name="dp_avg",
                binary_control=model.bp1
            )

  
        
            index_specs = [
            IndexSpec("np", model.np),
            IndexSpec("nf", model.nf),                   
            IndexSpec("nl", model.nl),
            IndexSpec("ns", model.ns),
            IndexSpec("nr1", model.nr1),
            IndexSpec("nr2", model.nr2),
        ]

            add_log_reformulation_constraints(
                model=model,
                reform_block=model.reform,
                reformulation_specs=[IndexSpec("np", model.np),IndexSpec("nf", model.nf),IndexSpec("nl", model.nl)],
                index_specs=index_specs,
                v_name="frac_p",
                binary_control=model.b_e_f2
            )

            

            add_log_reformulation_constraints(
                model=model,
                reform_block=model.reform,
                reformulation_specs=[IndexSpec("np", model.np),IndexSpec("nf", model.nf),IndexSpec("nl", model.nl)],
                index_specs=index_specs,
                v_name="ms_p",
                binary_control= model.b_e_f2
            )

            add_log_reformulation_constraints(
                model=model,
                reform_block=model.reform,
                reformulation_specs=[IndexSpec("nl", model.nl)],
                index_specs=index_specs,
                v_name="ms",
                binary_control=model.b_h1
            )

   
            

    # ----------------------------------------------------------------------
    # No. of replacements for 10 years operation
    # ----------------------------------------------------------------------

    enable =1
    if enable == 1:

        model.a35d = Set(initialize=['lower1', 'upper1', 'lower2', 'upper2']) # No. of replacement liners per 10 years
        @model.Constraint(model.nl, model.ns, model.a35d)    
        def a35d_rule(model, nl, ns, bound):
            
            LHS = model.N_r[nl,ns] 
            big_M = 10 * model.N_r_up[nl]
            binary = model.b[nl,ns]
    
            RHS1 = model.N_r_low[nl]
            RHS2 = model.N_r_up[nl]
            RHS3 = 0
            return bigM_relaxation(LHS, RHS1, RHS2, RHS3, big_M, binary, bound)

        
        model.a48 = Set(initialize=['lower1', 'upper1', 'lower2', 'upper2']) # No. of replacement liners per 10 years
        @model.Constraint(model.nl, model.ns, model.a48)    
        def a48_rule(model, nl, ns, bound):
            
            LHS = model.N_r[nl,ns] 
            big_M = 1000
            binary = model.b[nl,ns]
            if nl == 3 or nl == 1:
                RHS1 = model.erosion[nl,ns] / 15 * 10
                RHS2 = model.erosion[nl,ns] / 15 * 10 + 1 - 10**-6
            else:
                RHS1 = 1
                RHS2 = RHS1
            RHS3 = 0
            return bigM_relaxation(LHS, RHS1, RHS2, RHS3, big_M, binary, bound)
        


    # ----------------------------------------------------------------------
    # Equipment cost
    # ----------------------------------------------------------------------
    enable = 1
    if enable == 1:
        model.a27_l2= Set(initialize=['lower1', 'upper1', 'lower2', 'upper2']) # No. of replacement liners per 10 years
        @model.Constraint(model.nl, model.ns, model.a27_l2)    
        def a27_l2_rule(model, nl, ns, bound):
            LHS = model.cost[nl,ns]
            big_M = 10 * model.cost_up[nl]
            binary = model.b[nl,ns]   
            RHS1 = model.cost_low[nl]
            RHS2 = model.cost_up[nl]
            RHS3 = 0
            return bigM_relaxation(LHS, RHS1, RHS2, RHS3, big_M, binary, bound)

        model.a27_l2b= Set(initialize=['lower1', 'upper1', 'lower2', 'upper2']) # No. of replacement liners per 10 years
        @model.Constraint(model.nl, model.ns, model.a27_l2b)    
        def a27_l2b_rule(model, nl, ns, bound):
            if nl == 2: 
                return model.cost_o[nl,ns] == 0.1
            else:
                LHS = model.cost_o[nl,ns]
                big_M = 10 * model.cost_o_up[nl]
                binary = model.b[nl,ns]   
            
                RHS1 =  model.cost_o_low[nl]
                RHS2 = model.cost_o_up[nl]
                RHS3 = 0
                return bigM_relaxation(LHS, RHS1, RHS2, RHS3, big_M, binary, bound)


      
        
        if model.option == 1  :
            model.a27 = Set(initialize=['lower1', 'upper1', 'lower2', 'upper2']) # Capital cost of facilities
            @model.Constraint(model.nl, model.ns, model.a27)   
            def a27_rule(model, nl, ns, bound):       
                constant1 = 10 ** model.cost_K1[nl] # Cost equation constant
                if nl == 1 or nl ==3:
                    constant2 = 0.0254 ** model.cost_K2[nl] # Diameter in to m conversion
                if nl == 2:
                    constant2 = 0.0254 ** (model.cost_K2[nl] * 3) # Diameter in to m conversion  
                        
                if nl == 1 or nl ==3:
                    constant3 = 4 # Material cost  #Stainless steel 316   #Towler and Sinnot #Rawlins 2001
                if nl == 2:
                    constant3 = 1 * 1.3 # carbon steel  #Scaled for internals

                constant4 = 798.8 / 397 #CEPCI (2024) / CEPCI (2002) # https://toweringskills.com/financial-analysis/cost-indices/ # 
                constant = constant1 * constant2 * constant3 * constant4
                
                if nl == 1 or nl ==3:
                    term1 = model.D[nl,ns] ** model.cost_K2[nl] # Diameter in inches
                if nl == 2:
                    term1 = (3.14 / 4 * model.D[nl,ns] ** 2 * model.H[nl,ns]) ** model.cost_K2[nl] # Volume in m3
                term2 = (model.q[1,nl,ns]+ model.q[2,nl,ns]) * 1000 # Liquid production capacity in BPD
                
                #term3 = 1 # model.N_r[nl,ns] # No .of replacements
                term3 = model.N_r[nl,ns] # No .of replacements
                if nl <= 2:
                    term4 = 1
                if nl == 3:
                    term4 = model.N_s[nl,ns] # No. of liners


                LHS = model.cost[nl,ns]   # in $/BPD
                big_M = 10 * model.cost_up[nl]
                binary = model.b[nl,ns]
        
                RHS1 = constant * term1 * term4 * term3 / term2 
                RHS2 = RHS1  
                RHS3 = 0
                return bigM_relaxation(LHS, RHS1, RHS2, RHS3, big_M, binary, bound) 
            
            model.a27b = Set(initialize=['lower1', 'upper1', 'lower2', 'upper2']) # Capital cost of facilities
            @model.Constraint(model.nl, model.ns, model.a27b)   
            def a27b_rule(model, nl, ns, bound):  
                if nl ==2:
                    return Constraint.Skip
                else:
                   
                    constant1 = 10 ** model.cost_K1[2] # Cost equation constant
                    
                    constant2 = 0.0254 ** (model.cost_K2[2] * 3) # Diameter in to m conversion  
                            
                    if nl == 1 or nl ==3:
                        constant3 = 1 # carbon steel 
                    if nl == 2:
                        constant3 = 1 # carbon steel 

                    constant4 = 798.8 / 397 #CEPCI (2024) / CEPCI (2002) # https://toweringskills.com/financial-analysis/cost-indices/ # 
                    constant = constant1 * constant2 * constant3 * constant4
                    
                    # if nl == 1 or nl ==3:
                    #     term1 = model.D_o[nl,ns] ** model.cost_K2[nl] # Diameter in inches
                    # if nl == 2:
                    if nl == 1:
                        term3 = model.D[nl,ns] * 6 * 1.2 #Height of the enclosing vesssel, scaled based on the height of the hydrocyclone
                    if nl == 3:
                        term3 = model.D[nl,ns] * 6 * 1.5
                    term1 = (3.14 / 4 * model.D_o[nl,ns] ** 2 * term3) ** model.cost_K2[2] # Volume in m3
                    term2 = (model.q[1,nl,ns]+ model.q[2,nl,ns]) * 1000 # Liquid production capacity in BPD
                               

                    LHS = model.cost_o[nl,ns]   # in $/BPD
                    big_M = 10 * model.cost_o_up[nl]
                    binary = model.b[nl,ns]

                    RHS1 = constant * term1  / term2
                    RHS2 = RHS1  
                    RHS3 = 0
                    return bigM_relaxation(LHS, RHS1, RHS2, RHS3, big_M, binary, bound)
        
        if model.option == 2:
            enable = 1
            if enable == 1:

                model.a27_l1 = Set(initialize=['lower1', 'upper1'])   #Equality constraint
                @model.Constraint(model.nf, model.nl, model.ns, model.a27_l1)   
                def a27_l1_rule(model, nf, nl, ns, bound):
                    constant1 = 10 ** model.cost_K1[nl] # Cost equation constant
                    if nl == 1 or nl ==3:
                        constant2 = 0.0254 ** model.cost_K2[nl] # Diameter in to m conversion
                    if nl == 2:
                        constant2 = 0.0254 ** (model.cost_K2[nl] * 3)

                    if nl == 1 or nl ==3:
                        constant3 = 4 # Material cost  #Stainless steel 316   #Towler and Sinnot # Rawlins 2001
                    if nl == 2:
                        constant3 = 1 * 1.3 # carbon steel  #Scaled for internals

                    constant4 = 798.8 / 397 #CEPCI (2024) / CEPCI (2002) # https://toweringskills.com/financial-analysis/cost-indices/ # 
                    constant = constant1 * constant2 * constant3 * constant4
                    
                    # if nl == 1 or nl ==3:
                    #     term1 = model.D[nl,ns] ** model.cost_K2[nl] # Diameter in inches
                    # if nl == 2:
                    #     term1 = model.V[nl,ns] ** model.cost_K2[nl] # Volume in m3
                    # term2 = model.q[1,nl,ns]+ model.q[2,nl,ns] # Liquid production capacity in BPD
                    
                    if nl== 1 or nl ==3:
                        term3 =sum(model.log_N_r[nl,ns,nr1,nr2] - log10(model.N_r_sf1[nl,nr1]) * model.b_log_N_r[nl,ns,nr1,nr2] for nr1 in model.nr1 for nr2 in model.nr2)
                    if nl == 2:
                        term3 = log10(1)
                    #term3 =  log10(1)  #model.N_r[nl,ns] # No .of replacements 
                    
                    if nl <= 2:
                        term4 = log10(1)
                    if nl == 3:
                        N_s_term =sum(model.log_N_s[nl,ns,nr1,nr2] - log10(model.N_s_sf1[nl,nr1]) * model.b_log_N_s[nl,ns,nr1,nr2] for nr1 in model.nr1 for nr2 in model.nr2)

                        term4 =  N_s_term #sum((model.log_N_s[nl,ns,nr1,nr2] -log10(model.N_s_sf1[nl,nr1]) * model.b_log_N_s[nl,ns,nr1,nr2]) for nr1 in model.nr1 for nr2 in model.nr2)

                    if nl == 1 or nl == 3:

                        if nl ==3:
                            D_term =  sum(model.log_D[nl,ns,nr1,nr2] -log10(model.D_sf1[nl,nr1]) * model.b_log_D[nl,ns,nr1,nr2] for nr1 in model.nr1 for nr2 in model.nr2) 
                        if nl == 1:
                            D_term =  sum(model.log_D[nl,ns,nr1,nr2] -log10(model.D_sf1[nl,nr1]) * model.b_log_D[nl,ns,nr1,nr2] for nr1 in model.nr1 for nr2 in model.nr2) 


                        LHS = (sum(model.log_cost[nl,ns,nr1,nr2]  for nr1 in model.nr1 for nr2 in model.nr2) 
                        - (log10(constant) 
                        + model.cost_K2[nl] * D_term # sum((model.log_D[nl,ns,nr1,nr2] - log10(model.D_sf1[nl,nr1]) * model.b_log_D[nl,ns,nr1,nr2]) for nr1 in model.nr1 for nr2 in model.nr2)  
                        - sum((model.log_q_suml[nl,ns,nr1,nr2] + ( -log10(model.q_suml_sf1[nl,nr1]) + log10(1000)) * model.b_log_q_suml[nl,ns,nr1,nr2]) for nr1 in model.nr1 for nr2 in model.nr2)
                        +sum((log10(model.cost_sf1[nl,nr1]) * model.b_log_cost[nl,ns,nr1,nr2]) for nr1 in model.nr1 for nr2 in model.nr2)
                        + term3 + term4)
                        )

                    if nl == 2:
                        LHS = (sum(model.log_cost[nl,ns,nr1,nr2]  for nr1 in model.nr1 for nr2 in model.nr2) 
                        - (log10(constant) 
                         + model.cost_K2[nl] * log10(3.14/4)                                               
                         + 2 * model.cost_K2[nl] * sum((model.log_D[nl,ns,nr1,nr2] - log10(model.D_sf1[nl,nr1]) * model.b_log_D[nl,ns,nr1,nr2]) for nr1 in model.nr1 for nr2 in model.nr2)  
                         +  model.cost_K2[nl] * sum((model.log_H[nl,ns,nr1,nr2] - log10(model.H_sf1[nl,nr1]) * model.b_log_H[nl,ns,nr1,nr2]) for nr1 in model.nr1 for nr2 in model.nr2)  
                        - sum((model.log_q_suml[nl,ns,nr1,nr2] + ( -log10(model.q_suml_sf1[nl,nr1]) + log10(1000)) * model.b_log_q_suml[nl,ns,nr1,nr2]) for nr1 in model.nr1 for nr2 in model.nr2)
                        +sum((log10(model.cost_sf1[nl,nr1]) * model.b_log_cost[nl,ns,nr1,nr2]) for nr1 in model.nr1 for nr2 in model.nr2)
                        + term3 + term4)
                        )

                    big_M = 10 * log10(model.cost_ub[nl,0,model.nseg-1])
                    binary = model.b[nl,ns]
                 
                    return bigM_relaxation2(LHS,  big_M, binary, bound) 

                model.a27_l1b = Set(initialize=['lower1', 'upper1'])   #Equality constraint
                @model.Constraint(model.nf, model.nl, model.ns, model.a27_l1b)   
                def a27_l1b_rule(model, nf, nl, ns, bound):
                    if nl == 2:
                        return Constraint.Skip
                    else:
                        constant1 = 10 ** model.cost_K1[2] # Cost equation constant
                    
                        constant2 = 0.0254 ** (model.cost_K2[2] * 3) # Diameter in to m conversion  
                                
                        if nl == 1 or nl ==3:
                            constant3 = 1 # carbon steel 
                        if nl == 2:
                            constant3 = 1 # carbon steel 

                        constant4 = 798.8 / 397 #CEPCI (2024) / CEPCI (2002) # https://toweringskills.com/financial-analysis/cost-indices/ # 
                        constant = constant1 * constant2 * constant3 * constant4
                        
                        # if nl == 1 or nl ==3:
                        #     term1 = model.D_o[nl,ns] ** model.cost_K2[nl] # Diameter in inches
                        # if nl == 2:
                        if nl == 1:
                            term3 =  6 * 1.2 #Height of the enclosing vesssel, scaled based on the height of the hydrocyclone
                        if nl == 3:
                            term3 =  6 * 1.5
                       
                        
                        LHS = (sum(model.log_cost_o[nl,ns,nr1,nr2]  for nr1 in model.nr1 for nr2 in model.nr2) 
                        - (log10(constant) 
                         + model.cost_K2[2] * log10(3.14/4)                                               
                         + 2 * model.cost_K2[2] * sum((model.log_D_o[nl,ns,nr1,nr2] - log10(model.D_o_sf1[nl,nr1]) * model.b_log_D_o[nl,ns,nr1,nr2]) for nr1 in model.nr1 for nr2 in model.nr2)  
                         +  model.cost_K2[2] * sum((model.log_D[nl,ns,nr1,nr2] - log10(model.D_sf1[nl,nr1]) * model.b_log_D[nl,ns,nr1,nr2]) for nr1 in model.nr1 for nr2 in model.nr2)  
                         + model.cost_K2[2] * log10(term3)
                        - sum((model.log_q_suml[nl,ns,nr1,nr2] + ( -log10(model.q_suml_sf1[nl,nr1]) + log10(1000)) * model.b_log_q_suml[nl,ns,nr1,nr2]) for nr1 in model.nr1 for nr2 in model.nr2)
                        +sum((log10(model.cost_o_sf1[nl,nr1]) * model.b_log_cost_o[nl,ns,nr1,nr2]) for nr1 in model.nr1 for nr2 in model.nr2)
                        )
                        )

                        big_M = 10 * log10(model.cost_ub[nl,0,model.nseg-1])
                        binary = model.b[nl,ns]
                    
                        return bigM_relaxation2(LHS,  big_M, binary, bound)  
                
               
                index_specs = [
                    IndexSpec("nl", model.nl),
                    IndexSpec("ns", model.ns),
                    IndexSpec("nr1", model.nr1),
                    IndexSpec("nr2", model.nr2),
                ]
                
                add_log_reformulation_constraints(
                    model=model,
                    reform_block=model.reform,
                    reformulation_specs=[IndexSpec("nl", model.nl)],
                    index_specs=index_specs,
                    v_name="D",
                    binary_control=model.b
                )

               

                add_log_reformulation_constraints(
                    model=model,
                    reform_block=model.reform,
                    reformulation_specs=[IndexSpec("nl", model.nl)],
                    index_specs=index_specs,
                    v_name="cost",
                    binary_control=model.b
                )

                add_log_reformulation_constraints(
                    model=model,
                    reform_block=model.reform,
                    reformulation_specs=[IndexSpec("nl", model.nl)],
                    index_specs=index_specs,
                    v_name="cost_o",
                    binary_control=model.b
                )

          

  
    
    @model.Constraint() # Total capital cost ($/BPD)
    def a29_rule(model):         
        return model.cost_T == sum(model.c_delta[nl,ns] *( model.cost[nl,ns] + model.cost_o[nl,ns])  for nl in model.nl for ns in model.ns) - sum(model.c_delta[2,ns] *( model.cost_o[2,ns])  for ns in model.ns)
    
    # ----------------------------------------------------------------------
    # Accumulation
    # ----------------------------------------------------------------------
    enable = 1

    if enable == 1:
        model.a50_l1 = Set(initialize=['lower1', 'upper1', 'lower2', 'upper2']) # Particle size with the highest impact on erosion extent
        @model.Constraint( model.nl, model.ns, model.a50_l1)    
        def a50_l1_rule(model, nl, ns, bound):
            
            LHS = model.acc_h[nl,ns] 
            big_M = 10 * model.acc_h_up[nl]
            binary = model.b_h1[nl,ns]
            
            RHS1 = model.acc_h_low[nl]
            if nl == 1 or nl ==3:
                RHS2 = model.acc_h_low[nl]
            else:
                RHS2 = model.acc_h_up[nl]
            RHS3 = 0
            return bigM_relaxation(LHS, RHS1, RHS2, RHS3, big_M, binary, bound)
        
        model.a50_l5 = Set(initialize=['lower1', 'upper1', 'lower2', 'upper2']) # Particle size with the highest impact on erosion extent
        @model.Constraint( model.nl, model.ns, model.a50_l5)    
        def a50_l5_rule(model, nl, ns, bound):
            
            LHS = model.void_1[nl,ns] 
            big_M = 10 * model.void_1_up[nl]
            binary = model.b_h1[nl,ns]
            
            RHS1 = model.void_1_low[nl]
            if nl == 1 or nl ==3:
                RHS2 = model.void_1_low[nl]
            else:
                RHS2 = model.void_1_up[nl]
            RHS3 = 0
            return bigM_relaxation(LHS, RHS1, RHS2, RHS3, big_M, binary, bound)
        
        model.a50_l8 = Set(initialize=['lower1', 'upper1', 'lower2', 'upper2']) # Particle size with the highest impact on erosion extent
        @model.Constraint( model.nl, model.ns, model.a50_l8)    
        def a50_l8_rule(model, nl, ns, bound):
            
            LHS = model.void[nl,ns] 
            big_M = 10 * model.void_up[nl]
            binary = model.b_h1[nl,ns]
            
            RHS1 = model.void_low[nl]
            if nl == 1 or nl ==3:
                RHS2 = model.void_low[nl]
            else:
                RHS2 = model.void_up[nl]
            RHS3 = 0
            return bigM_relaxation(LHS, RHS1, RHS2, RHS3, big_M, binary, bound)
        
        model.a50_l7 = Set(initialize=['lower1', 'upper1', 'lower2', 'upper2']) # Particle size with the highest impact on erosion extent
        @model.Constraint( model.nl, model.ns, model.a50_l7)    
        def a50_l7_rule(model, nl, ns, bound):
            if nl == 2:
                LHS = model.void[nl,ns] 
                big_M = 10 * model.void_up[nl]
                binary = model.b_h1[nl,ns]
                
                RHS1 = 1 - (1-(1-((1-0.416)*model.void_1[nl,ns]+0.416)*exp(-0.829*0.0375))*0.5**0.862)
                RHS2 = RHS1
                RHS3 = 0
                return bigM_relaxation(LHS, RHS1, RHS2, RHS3, big_M, binary, bound)
            
            else:
                return Constraint.Skip
            
        model.a50_l11 = Set(initialize=['lower1', 'upper1', 'lower2', 'upper2']) # Particle size with the highest impact on erosion extent
        @model.Constraint( model.nl, model.ns, model.a50_l11)    
        def a50_l11_rule(model, nl, ns, bound):
        
            LHS = model.ms[nl,ns] 
            big_M = 10 * model.ms_up[nl]
            binary = model.b_h1[nl,ns]
            
            RHS1 = sum(model.mp[np,nf,nl,ns] - model.mc[np,nf,nl,ns] for np in model.np for nf in model.nf)
            RHS2 = RHS1
            RHS3 = 0
            return bigM_relaxation(LHS, RHS1, RHS2, RHS3, big_M, binary, bound)
        
        model.a50_l11b = Set(initialize=['lower1', 'upper1', 'lower2', 'upper2']) # Particle size with the highest impact on erosion extent
        @model.Constraint(model.np, model.nf, model.nl, model.ns, model.a50_l11b)    
        def a50_l11b_rule(model,np,nf, nl, ns, bound):
        
            LHS = model.ms_p[np,nf,nl,ns] 
            big_M = 10 * model.ms_up[nl]
            binary = model.b_e_f2[np,nf,nl,ns]
            
            RHS1 = (model.mpT[np,nf,nl,ns] - model.mc[np,nf,nl,ns] )
            RHS2 = RHS1
            RHS3 = 0
            return bigM_relaxation(LHS, RHS1, RHS2, RHS3, big_M, binary, bound)

        model.a50_l12 = Set(initialize=['lower1', 'upper1', 'lower2', 'upper2']) # Particle size with the highest impact on erosion extent
        @model.Constraint( model.nl, model.ns, model.a50_l12)    
        def a50_l12_rule(model, nl, ns, bound):

            LHS = model.b_h1[nl,ns] + model.b_h2[nl,ns] 
            big_M = 10 
            binary = model.b[nl,ns]
            # if nl == 2:
            #     RHS1 = 1
            # else:
            #     RHS1 = 0
            RHS1 = 1
            RHS2 = RHS1
            RHS3 = 0
            return bigM_relaxation(LHS, RHS1, RHS2, RHS3, big_M, binary, bound)
        
        # model.a50_l13 = Set(initialize=['lower1', 'upper1']) # acc_h set 0 when there is no separation  #Removed constraints
        # @model.Constraint( model.nl, model.ns, model.a50_l13)    
        # def a50_l13_rule(model, nl, ns, bound):

        #     LHS = model.acc_h[nl,ns] 
        #     big_M = 10 
        #     binary = model.b_h2[nl,ns]
           
        #     return bigM_relaxation2(LHS,  big_M, binary, bound)
        
        # model.a50_l13b = Set(initialize=['lower1', 'upper1']) # acc_h set 0 when there is no separation
        # @model.Constraint( model.nl, model.ns, model.a50_l13b)    
        # def a50_l13b_rule(model, nl, ns, bound):
        #     if nl == 1 or nl ==3:
        #         LHS = model.acc_h[nl,ns] 
        #         big_M = 10 
        #         binary = model.b_h1[nl,ns]
            
        #         return bigM_relaxation2(LHS,  big_M, binary, bound)
        #     else:
        #         return Constraint.Skip

    
        # @model.Constraint( model.nl, model.ns)    
        # def a50_l13b_rule(model, nl, ns):
        #     if nl == 1 or nl ==3:
        #         return model.b_h2[nl,ns] == model.b[nl,ns]
               
        #     else:
        #         return Constraint.Skip
        
        @model.Constraint(model.np,model.nf, model.nl, model.ns)    
        def a50_l14_rule(model, np,nf,nl, ns):

            return  sum(model.b_np2_f[np,nf,nl,ns] +  model.b_np3_f[np,nf,nl,ns] for np in model.np for nf in model.nf) >= - 100 * (1-model.b_h1[nl,ns]) + 1
        
        @model.Constraint(model.np,model.nf, model.nl, model.ns)    
        def a50_l14b_rule(model, np,nf,nl, ns):

            return  sum(model.b_np2_f[np,nf,nl,ns] +  model.b_np3_f[np,nf,nl,ns] for np in model.np for nf in model.nf) <= 100 * (1-model.b_h2[nl,ns]) + 0
        

        
        model.a50_l15 = Set(initialize=['lower1', 'upper1']) # acc_h set 0 when there is no separation
        @model.Constraint( model.nl, model.ns, model.a50_l15)    
        def a50_l15_rule(model, nl, ns, bound):
    
            LHS = sum( model.b_h[nl,ns] for nl in model.nl for ns in model.ns) - 1
            big_M = 10 
            binary = model.b[nl,ns]
        
            return bigM_relaxation2(LHS,  big_M, binary, bound)
           
        
        @model.Constraint( model.nl, model.ns)    
        def a50_l16_rule(model,  nl, ns):
            return  model.b_h[nl,ns]  <= model.b_h1[nl,ns]
        
        model.a50_l17 = Set(initialize=['lower1', 'upper1']) # acc_h set 0 when there is no separation
        @model.Constraint( model.nl, model.ns, model.a50_l17)    
        def a50_l17_rule(model, nl, ns, bound):

            LHS = model.acc_h_max_1 - model.acc_h[nl,ns]
            big_M = 10 
            binary = model.b_h[nl,ns] 
           
            return bigM_relaxation2(LHS,  big_M, binary, bound)
        
        
        model.a50_l181 = Set(initialize=['lower1', 'upper1', 'lower2', 'upper2']) # Separation performance     
        @model.Constraint( model.a50_l181 )    
        def a50_l181_rule(model,  bound):
            
            LHS = model.acc_h_max
            big_M = 10 
            binary =model.b_acc_h_max
            RHS1 = 0.01
            RHS2 = RHS1
            RHS3 = model.acc_h_max_1
            return bigM_relaxation(LHS, RHS1, RHS2, RHS3, big_M, binary, bound)

        @model.Constraint()    
        def a50_1191c_rule(model):
            return model.acc_h_max_1 <=   10 * (1-model.b_acc_h_max) + 0.01

                                     
        if model.option == 1:
            model.a50_l2 = Set(initialize=['lower1', 'upper1', 'lower2', 'upper2']) # Particle size with the highest impact on erosion extent
            @model.Constraint( model.nl, model.ns, model.a50_l2)    
            def a50_l2_rule(model, nl, ns, bound):
                if nl == 2:
                    LHS = model.acc_h[nl,ns] * ((3.14/4 * model.D[nl,ns]**2) * ( model.void[nl,ns])) * model.H_f[2,nl,ns] * 0.0254 ** 3
                    big_M = 10 * model.acc_h_up[nl] * ((3.14/4 * model.D_up[nl]**2) * (model.void_up[nl])) * model.H_f_up[2,nl] * 0.0254 ** 3
                    binary = model.b_h1[nl,ns]
                    
                    RHS1 = model.ms[nl,ns]  * model.set_time / model.rho_s # kg/ day * day
                    RHS2 = RHS1
                    RHS3 = 0
                    return bigM_relaxation(LHS, RHS1, RHS2, RHS3, big_M, binary, bound)
                else:
                    return Constraint.Skip
                
            model.a50_l6 = Set(initialize=['lower1', 'upper1', 'lower2', 'upper2']) # Particle size with the highest impact on erosion extent
            @model.Constraint( model.nl, model.ns, model.a50_l6)    
            def a50_l6_rule(model, nl, ns, bound):
                if nl == 2:
                    LHS = model.void_1[nl,ns] 
                    big_M = 10 * model.void_1_up[nl]
                    binary = model.b_h1[nl,ns]
                    
                    RHS1 = exp(-0.0142*2.65* model.dp_avg[nl,ns])
                    RHS2 = RHS1
                    RHS3 = 0
                    return bigM_relaxation(LHS, RHS1, RHS2, RHS3, big_M, binary, bound)
                else:
                    return Constraint.Skip
                
        if model.option == 2:

            model.a50_l9 = Set(initialize=['lower1', 'upper1']) # Particle size with the highest impact on erosion extent
            @model.Constraint( model.nl, model.ns, model.a50_l9)    
            def a50_l9_rule(model, nl, ns, bound):
                if nl == 2:

                    
                    term1 = (sum(model.log_void_1[nl,ns,nr1,nr2] - (log10(model.void_1_sf1[nl,nr1]) * model.b_log_void_1[nl,ns,nr1,nr2]) for nr1 in model.nr1 for nr2 in model.nr2)
                                * log(10))

                    term2 = -0.0142*2.65* model.dp_avg[nl,ns]

                    LHS = term1 - term2
                    

                    big_M = 10 * log10(model.void_1_ub[nl,0,model.nseg-1])
                    binary = model.b_h1[nl,ns]
                
                    return bigM_relaxation2(LHS,  big_M, binary, bound)  
            
                else:
                    return Constraint.Skip
                
            model.a50_l10 = Set(initialize=['lower1', 'upper1']) # Particle size with the highest impact on erosion extent
            @model.Constraint( model.nl, model.ns, model.a50_l10)    
            def a50_l10_rule(model, nl, ns, bound):
                if nl == 2:
                    #model.acc_h[nl,ns] * ((3.14/4 * model.D[nl,ns]**2) * (1 - model.void[nl,ns])) * model.H_f[2,nl,ns]
                    
                    term1 = (sum(model.log_acc_h[nl,ns,nr1,nr2] - (log10(model.acc_h_sf1[nl,nr1]) * model.b_log_acc_h[nl,ns,nr1,nr2]) for nr1 in model.nr1 for nr2 in model.nr2)
                               +log10(0.0254 ** 3) + log10(3.14 / 4 ) + 2 * sum(model.log_D[nl,ns,nr1,nr2] - (log10(model.D_sf1[nl,nr1]) * model.b_log_D[nl,ns,nr1,nr2]) for nr1 in model.nr1 for nr2 in model.nr2)
                                + sum(model.log_void[nl,ns,nr1,nr2] - (log10(model.void_sf1[nl,nr1]) * model.b_log_void[nl,ns,nr1,nr2]) for nr1 in model.nr1 for nr2 in model.nr2)
                                +sum(model.log_H_f[2,nl,ns,nr1,nr2] - (log10(model.H_f_sf1[2,nl,nr1]) * model.b_log_H_f[2,nl,ns,nr1,nr2]) for nr1 in model.nr1 for nr2 in model.nr2)
                            
                                  )

                    term2 = (sum(model.log_ms[nl,ns,nr1,nr2] - (log10(model.ms_sf1[nl,nr1]) * model.b_log_ms[nl,ns,nr1,nr2]) for nr1 in model.nr1 for nr2 in model.nr2)
                        +log10(model.set_time / model.rho_s)
                    )

                    LHS = term1 - term2
                    

                    big_M = 10 * log10(model.acc_h_ub[nl,0,model.nseg-1])
                    binary = model.b_h1[nl,ns]
                
                    return bigM_relaxation2(LHS,  big_M, binary, bound)  
            
                else:
                    return Constraint.Skip
                
            index_specs = [
                    IndexSpec("nl", model.nl),
                    IndexSpec("ns", model.ns),
                    IndexSpec("nr1", model.nr1),
                    IndexSpec("nr2", model.nr2),
                ]
                
            add_log_reformulation_constraints(
                model=model,
                reform_block=model.reform,
                reformulation_specs=[IndexSpec("nl", model.nl)],
                index_specs=index_specs,
                v_name="void",
                binary_control=model.b_h1
            )

            

            add_log_reformulation_constraints(
                model=model,
                reform_block=model.reform,
                reformulation_specs=[IndexSpec("nl", model.nl)],
                index_specs=index_specs,
                v_name="void_1",
                binary_control=model.b_h1
            )

            add_log_reformulation_constraints(
                model=model,
                reform_block=model.reform,
                reformulation_specs=[IndexSpec("nl", model.nl)],
                index_specs=index_specs,
                v_name="acc_h",
                binary_control=model.b_h1
            )

           

    @model.Constraint( model.nl, model.ns)    
    def a50_l18_rule(model, nl, ns):
        return  model.acc_h[nl,ns] <= model.acc_h_max_1
                    

    # ----------------------------------------------------------------------
    # Objective bounds 
    # ----------------------------------------------------------------------
    enable = value(model.enable_bounds)
    if enable == 1:
        
        if (model.option == 1 ) or (model.option == 2 and model.nseg>=2):
            @model.Constraint() # Total capital cost ($/BPD)
            def a291_rule(model):         
                return model.o >= model.o_lb
        if model.nseg >=2:
            @model.Constraint() # Total capital cost ($/BPD)
            def a291o_rule(model):         
                return model.o <= model.o_ub

        #if value(model.obj_select) == 4:
        @model.Constraint() # Total capital cost ($/BPD)
        def a291o2_rule(model):         
            return model.cost_T <= obj_bounds[3,o1]
        
        @model.Constraint() # Total capital cost ($/BPD)
        def a291o3_rule(model):         
            return model.acc_h_max <= obj_bounds[2,o1]
        
        @model.Constraint() # Total capital cost ($/BPD)
        def a291o1_rule(model):         
            return model.Fc_T <= obj_bounds[1,o1]
            
        @model.Constraint() # Total capital cost ($/BPD)
        def a291o4_rule(model):    
            # if model.option == 1:     
            return model.o <= o_ub2_decomp
            # else:
            #     return Constraint.Skip #model.o <= o_ub2_decomp
    
        
            

    

    
