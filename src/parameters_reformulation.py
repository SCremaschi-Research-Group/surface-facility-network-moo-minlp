import numpy 

if not hasattr(numpy, "float_"):
    numpy.float_ = numpy.float64
if not hasattr(numpy, "complex_"):
    numpy.complex_ = numpy.complex128

from pyomo.environ import *


import re
from pyomo.environ import Param, Var, NonNegativeReals, Binary  
from var_store import read_binary_from_store




#from main import filename
def load_parameters3(model,filename,log_dir,data,o2,o3,o_ub,seg_scheme,decomp):
    seg= value(model.nseg)
    prev_seg = seg - value(model.seg_inc)

    def flatten_param(data):
        """
        data must already be keyed by full Pyomo index tuples:
        (nl, nr1)
        (nl, nr1, nr2)
        """
        return dict(data)
    
    def build_scale_segments2(pmin, pmax, seg,scale_ref,  sf=1.0):
                                        
        """
        Build scaling factors, flags, and bounds for one parameter.
        
        Args:
            pmin (float): min value
            pmax (float): max value
            seg (int): number of segments per decade
            sf (float): scale factor
        
        Returns:
            sf_dict (dict): scaling factors
            sf2_dict (dict): active scale flags
            lb (ndarray): lower bounds [nscale, seg]
            ub (ndarray): upper bounds [nscale, seg]
        """
        nscale2 = value(model.nscale2) # No. of scales
        if nscale2 == 1:
            nscale = nscale2
        else:
           
            nscale = int(numpy.ceil(numpy.log10(round(pmax,value(model.nscale2)) / round(pmin,value(model.nscale2)))))
    
        if nscale==0:
            pmax= pmax*1.1
            nscale = int(numpy.ceil(numpy.log10(round(pmax,value(model.nscale2)) / round(pmin,value(model.nscale2)))))


        if nscale > nscale2:
            raise ValueError(f"Scale range too large: nscale={nscale}, allowed={nscale2}")

        sf_dict = numpy.zeros((nscale2))
        sf2_dict = numpy.zeros((nscale2))
        sf3_dict = {}
        lb = numpy.zeros((nscale2, seg))
        ub = numpy.zeros((nscale2, seg))


        if nscale2==1:
            scales = [1]

        elif nscale2==4:
            scales = [1,0.1,0.01, 10**-3]
        
        elif nscale2==5:
            scales = [1,0.1,0.01, 10**-3, 10**-4]
        elif nscale2==6:
            scales = [1,0.1,0.01, 10**-3, 10**-4, 10**-5]

       
            
        for k, mult in enumerate(scales):
            sf_dict[k] = mult * 10**0.1 / pmin

        

        for ns21 in model.nr1:
            seg_count=1
            sf2_dict[ns21] = 1 if ns21 < nscale else 0

            if seg>=2:
                if max(scale_ref[ns21,ns] for ns in range (0,seg))==0:
                    if seg_scheme == 1:
                        seg_count = seg
                    if seg_scheme == 2:    
                        seg_count= seg#max(seg-2,2) 
                    if seg_scheme == 3:    
                        seg_count= seg#max(seg-2,2) 
                    
                else:
                    seg_count = seg
                    # for ns2 in range (0,seg):
                    #     if scale_ref[ns21,ns2]==1:
                    #         seg_count=ns2+2
                            # if ns2==prev_seg:
                            #     seg_count=seg_count+1
           
            #seg_count=seg
     
            for ns2 in model.nr2:
                # if ns2<=seg_count-1:
                #     sf3_dict[ns21,ns2]=1
                # else:
                #     sf3_dict[ns21,ns2]=0
                if seg>=2:
                    if max(scale_ref[ns21,ns] for ns in range (0,seg)) == 0:
                        if ns2 <= seg_count-1: # == 0
                            sf3_dict[ns21,ns2] =  1
                        else:
                            sf3_dict[ns21,ns2] = 0
                    else:

                        sf3_dict[ns21,ns2] =  max(scale_ref[ns21,ns] for ns in range (0,seg))

                if seg == 1:
                    sf3_dict[ns21,ns2] = 1

                if sf3_dict[ns21,ns2] == 1:

                    if ns21 < nscale-1:
                        ratio = 10
                        # lb[ns21, ns2] = (1 + ((10) - 1)/seg_count * (ns2)) * 10**0.1
                        # ub[ns21, ns2] = (1 + ((10) - 1)/seg_count * (ns2+1)) * 10**0.1
                    else:  # last scale
                        
                        ratio = pmax / pmin / (10**(nscale-1)) 
                        if round(ratio,4)==1:
                            ratio=10
                    if nscale2 != 1:
                        ratio = 10
                    L = 10**0.1 
                    U =  10**0.1 * ratio
                    
                    # lb[ns21, ns2] = (1 + (ratio - 1)/seg_count * (ns2)) * 10**0.1
                    # ub[ns21, ns2] = (1 + (ratio - 1)/seg_count * (ns2+1)) * 10**0.1
                    lb[ns21, ns2] = L * (U / L) ** (ns2 / seg_count)
                    ub[ns21, ns2] = L * (U / L) ** ((ns2 + 1) / seg_count)
                
                else:
                    if ns21 < nscale-1:
                        ratio = 10
                    
                        # lb[ns21, ns2] = (1 + ((10) - 1)/seg_count * (0)) * 10**0.1
                        # ub[ns21, ns2] = (1 + ((10) - 1)/seg_count * (0+1)) * 10**0.1
                    else:  # last scale
                        
                        ratio = pmax / pmin / (10**(nscale-1)) 
                        if round(ratio,4)==1:
                            ratio=10

                            
                    # lb[ns21, ns2] = (1 + (ratio - 1)/seg_count * (0)) * 10**0.1
                    # ub[ns21, ns2] = (1 + (ratio - 1)/seg_count * (0+1)) * 10**0.1
                    if nscale2 != 1:
                        ratio = 10

                    L = 10**0.1
                    U =  10**0.1 * ratio
                    
                    # lb[ns21, ns2] = (1 + (ratio - 1)/seg_count * (ns2)) * 10**0.1
                    # ub[ns21, ns2] = (1 + (ratio - 1)/seg_count * (ns2+1)) * 10**0.1
                    lb[ns21, ns2] = L * (U / L) ** (ns2 / seg_count)
                    ub[ns21, ns2] = L * (U / L) ** ((ns2 + 1) / seg_count)



        return sf_dict, sf2_dict, sf3_dict, lb, ub, nscale
    

    # def read_var_from_log(filename, var_name):
    #     """
    #     Read a Pyomo variable from a stdout-redirected log file.

    #     Supports:
    #     - Scalars:        X:
    #     - Indexed vars:   X[i,j,k]:

    #     Returns:
    #     - float           if scalar (0.0 if not found)
    #     - dict[index]     if indexed (empty dict if not found)
    #     """

    #     header_re = re.compile(rf"^{re.escape(var_name)}(\[(.*?)\])?\s*:\s*$")
    #     value_re = re.compile(r"^Value:\s*([-+]?\d*\.?\d+(?:[eE][-+]?\d+)?)\s*$")

    #     values = {}
    #     current_idx = None
    #     is_indexed = False
    #     found_any = False

    #     with open(filename, "r") as f:
    #         for raw in f:
    #             line = raw.strip()

    #             if not line or line == "Variable:":
    #                 continue

    #             m = header_re.match(line)
    #             if m:
    #                 found_any = True
    #                 idx_str = m.group(2)

    #                 if idx_str is None:
    #                     current_idx = ()   # scalar
    #                 else:
    #                     is_indexed = True
    #                     current_idx = tuple(int(x.strip()) for x in idx_str.split(","))

    #                 continue
                
    #             if current_idx is not None:
    #                 m = value_re.match(line)
    #                 if m:
    #                     val = float(m.group(1))
    #                     values[current_idx] = val
    #                     current_idx = None

    #     # -------- NEW BEHAVIOR --------
    #     if not found_any:
    #         # Variable not found at all → zero
    #         if is_indexed:
    #             return {}
    #         elif model.obj_select == 1 or model.obj_select == 2:
                
    #             return 1
    #         elif model.obj_select == 3:
    #             return 1000
    #         else:
    #             return 0

    #     if not is_indexed:
    #         # Scalar
    #         return values.get((), 0.0)

    #     # Indexed
    #     return values



    import re
    import numpy as np

    def read_var_from_log(filename, var_name):
        """
        Read a scalar or Pyomo variable from a stdout-redirected log file.

        Supports:
        1. Scalar/solver-style values:
        Lower bound: 123.45
        Lower bound = 123.45

        2. Pyomo variable-style values:
        X:
        Value: 123.45

        3. Indexed Pyomo variables:
        X[1,2,3]:
        Value: 123.45

        Returns:
        - float       for scalar values
        - dict        for indexed variables
        - 0.0         if not found
        """

        number_pattern = r"([-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?|[-+]?inf|nan)"

        # Matches:
        # Lower bound: 123.45
        # Lower bound = 123.45
        scalar_same_line_re = re.compile(
            rf"^{re.escape(var_name)}\s*[:=]\s*{number_pattern}\s*$",
            re.IGNORECASE
        )

        # Matches:
        # X:
        # X[1,2,3]:
        header_re = re.compile(
            rf"^{re.escape(var_name)}(\[(.*?)\])?\s*:\s*$",
            re.IGNORECASE
        )

        # Matches:
        # Value: 123.45
        value_re = re.compile(
            rf"^Value:\s*{number_pattern}\s*$",
            re.IGNORECASE
        )

        values = {}
        current_idx = None
        is_indexed = False
        found_any = False

        with open(filename, "r") as f:
            for raw in f:
                line = raw.strip()

                if not line or line.lower() == "variable:":
                    continue

                # Case 1: same-line scalar value
                # Example: Lower bound: 123.45
                m = scalar_same_line_re.match(line)
                if m:
                    return float(m.group(1))

                # Case 2: Pyomo-style variable header
                # Example: X:
                # Example: X[1,2,3]:
                m = header_re.match(line)
                if m:
                    found_any = True
                    idx_str = m.group(2)

                    if idx_str is None:
                        current_idx = ()  # scalar
                    else:
                        is_indexed = True
                        current_idx = tuple(x.strip() for x in idx_str.split(","))

                    continue

                # Case 3: value on next line
                # Example: Value: 123.45
                if current_idx is not None:
                    m = value_re.match(line)

                    if m:
                        val = float(m.group(1))
                        values[current_idx] = val
                        current_idx = None

        if not found_any:
            return 0.0

        if not is_indexed:
            return values.get((), 0.0)

        return values
    # ================================================================
    # Index specification container
    # ================================================================
    class IndexSpec:
        """
        Container for an index definition.

        name : string name of the set on the model (e.g. "nl")
        set  : Pyomo Set object (e.g. model.nl)
        """
        def __init__(self, name, set_):
            self.name = name
            self.set = set_


    # ================================================================
    # Utility: create empty parameter dictionaries
    # ================================================================
    def make_param_dicts(names):
        return {name: {} for name in names}


    # ================================================================
    # Utility: create log-space variables (fully generic)
    # ================================================================
    def add_log_vars(model, prefix, index_specs):
        """
        Create log-space continuous and binary variables using
        arbitrary index structure.
        """
        sets = [idx.set for idx in index_specs]

        setattr(
            model,
            f"log_{prefix}",
            Var(*sets, within=NonNegativeReals),
        )

        setattr(
            model,
            f"b_log_{prefix}",
            Var(*sets, within=Binary),
        )



        setattr(
            model,
            f"{prefix}_r",
            Var(*sets, within=NonNegativeReals),
        )


    # ================================================================
    # Core logic: compute and store scale parameters
    # ================================================================
    from itertools import product

    def populate_scale_params(
        model,
        #reformulation_specs,   # <--- controls looping
        index_specs,            # full index structure
        seg,
        scale_ref,
        build_fn,
        low_param,
        up_param,
        target_dicts,
        prefix
    ):
        """
        Populate scaling parameters with fully controlled reformulation indices.
        """
        scen_set = index_specs[-3].set #[1] #Changed
        nr1_set = index_specs[-2].set #[2]
        nr2_set = index_specs[-1].set #[3]

        reformulation_specs = index_specs[:-3] #changed # added

        reform_sets = [idx.set for idx in reformulation_specs]

        # --------------------------------------------
        # Read previous binaries ONCE
        # --------------------------------------------
        prev_binaries = None
        if seg >= 2:
            # prev_binaries = read_binary_from_json(
            #     filename=f"run_MILP_{prev_seg:.0f}.txt",
            #     var_name=f"b_log_{prefix}",
            # )
            prev_binaries = read_binary_from_store(f"b_log_{prefix}")


            #prev_binaries = read_var_from_log(f"run1_{prev_seg:.0f}.log", f"b_log_{prefix}")
            
    

          

        # --------------------------------------------
        # Loop over reformulation keys
        # --------------------------------------------

        for idx_vals in product(*reform_sets):
            key = idx_vals
            if not isinstance(key, tuple):
                key = (key,)
           
            #key = idx_vals if len(idx_vals) > 1 else idx_vals[0]
            
            pmin = low_param[key]
            pmax = up_param[key]

            if seg >= 2 and prev_binaries is not None:
            
                for nr1 in nr1_set:
                    for nr2 in nr2_set:
                        # if nr2 == 0:
                        #     continue
                        # if prefix == "mc2" or prefix == "mp":
                        #     scale_ref[nr1, nr2] = 1 # max(prev_binaries.get((*key, s, nr1, nr2), 0) for s in scen_set)
                        # else:
                        scale_ref[nr1, nr2] = max(prev_binaries.get((*key, s, nr1, nr2), 0) for s in scen_set)


            sf1, sf2, sf3, lb, ub, _ = build_fn(
                pmin, pmax, seg, scale_ref
            )

            for nr1 in nr1_set:
                target_dicts["sf1"][(key, nr1)] = sf1[nr1]
                target_dicts["sf2"][(key, nr1)] = sf2[nr1]

                for nr2 in nr2_set:
                    target_dicts["sf3"][(key, nr1, nr2)] = sf3[nr1, nr2]
                    target_dicts["lb"][(key, nr1, nr2)] = lb[nr1, nr2]
                    target_dicts["ub"][(key, nr1, nr2)] = ub[nr1, nr2]



    # ================================================================
    # Utility: generate Param layouts dynamically
    # ================================================================
    def get_param_layouts(index_specs):
        """
        Generate parameter layouts using index specifications.
        """
        names = [idx.name for idx in index_specs]

        return {
            "sf1": (*names[:-3], names[-2]), #First term was names[0]
            "sf2": (*names[:-3], names[-2]),
            "sf3": (*names[:-3], names[-2], names[-1]),
            "lb":  (*names[:-3], names[-2], names[-1]),
            "ub":  (*names[:-3], names[-2], names[-1]), #(names[0], names[2], names[3]) changed
        }


    # ================================================================
    # Utility: attach Params to model
    # ================================================================
    def add_params(model, prefix, data_dict, layouts):
        """
        Attach Pyomo Params using dynamic layouts.
        """
        for suffix, dims in layouts.items():
            name = f"{prefix}_{suffix}"
            indices = [getattr(model, d) for d in dims]

            setattr(
                model,
                name,
                Param(
                    *indices,
                    initialize=flatten_param(data_dict[suffix]),
                ),
            )


    # ================================================================
    # Main API: fully define a segmented variable family
    # ================================================================
    def add_segmented_variable(
        model,
        prefix,
        index_specs,
        seg,
        scale_ref,
        build_fn,
        low_param= None,
        up_param = None,
    ):
        """
        Create all Params and Vars for a segmented variable family.

        index_specs defines index order and meaning explicitly.
        """
        param_dicts = make_param_dicts(
            ["sf1", "sf2", "sf3", "lb", "ub"]
        )

        # --------------------------------------------------
        # Auto-detect bounds from prefix if not provided
        # --------------------------------------------------
        if low_param is None:
            try:
                low_param = getattr(model, f"{prefix}_low")
            except AttributeError:
                raise AttributeError(
                    f"Model has no attribute '{prefix}_low'. "
                    f"Either define it or pass low_param explicitly."
                )

        if up_param is None:
            try:
                up_param = getattr(model, f"{prefix}_up")
            except AttributeError:
                raise AttributeError(
                    f"Model has no attribute '{prefix}_up'. "
                    f"Either define it or pass up_param explicitly."
                )


        populate_scale_params(
            model=model,
            index_specs=index_specs,
            seg=seg,
            scale_ref=scale_ref,
            build_fn=build_fn,
            low_param=low_param,
            up_param=up_param,
            target_dicts=param_dicts,
            prefix=prefix
        )

        layouts = get_param_layouts(index_specs)
        add_params(model, prefix, param_dicts, layouts)
        add_log_vars(model, prefix, index_specs)


    # ----------------------------------------------------------------------
    # Reformulation variables
    # ----------------------------------------------------------------------

    if model.option == 2:

        scale_ref={}

        # ----------------------------------------------------------------------
        # Flow rates
        # ----------------------------------------------------------------------

        index_specs = [
            IndexSpec("nf", model.nf),
            IndexSpec("nl", model.nl),
            IndexSpec("ns2", model.ns2),
            IndexSpec("ns", model.ns),            
            IndexSpec("nr1", model.nr1),
            IndexSpec("nr2", model.nr2),
        ]
      
        enable = 1
        if enable == 1:



            index_specs = [
            IndexSpec("nf", model.nf),
            IndexSpec("nl", model.nl),
            IndexSpec("ns", model.ns),
            IndexSpec("nr1", model.nr1),
            IndexSpec("nr2", model.nr2),
        ]


            add_segmented_variable(
                model=model,
                prefix="q",
                #reformulation_specs = reformulation_specs,
                index_specs=index_specs,
                seg=seg,
                scale_ref=scale_ref,
                build_fn=build_scale_segments2,
          
            )

        

        # ----------------------------------------------------------------------
        # Fluid properties
        # ----------------------------------------------------------------------

        # ----------------------------------------------------------------------
        # Density and viscosity- mixed; Solid and liquid desnity differential
        # ----------------------------------------------------------------------  

       
        index_specs = [
            IndexSpec("nl", model.nl),
            IndexSpec("ns", model.ns),
            IndexSpec("nr1", model.nr1),
            IndexSpec("nr2", model.nr2),
        ]

        enable = 1
        if enable == 1:

            add_segmented_variable(
                model=model,
                prefix="q_sumf",
                #reformulation_specs = reformulation_specs,
                index_specs=index_specs,
                seg=seg,
                scale_ref=scale_ref,
                build_fn=build_scale_segments2,
          
            )

            add_segmented_variable(
                model=model,
                prefix="q_suml",
                #reformulation_specs = reformulation_specs,
                index_specs=index_specs,
                seg=seg,
                scale_ref=scale_ref,
                build_fn=build_scale_segments2,
               
            )

  
            

        
        # ----------------------------------------------------------------------
        # Residence time
        # ----------------------------------------------------------------------
      
        enable = 1
        if enable == 1:
            index_specs = [
            IndexSpec("nf", model.nf),
            IndexSpec("nl", model.nl),
            IndexSpec("ns", model.ns),
            IndexSpec("nr1", model.nr1),
            IndexSpec("nr2", model.nr2),
        ]
            add_segmented_variable(
                model=model,
                prefix="tau",
                #reformulation_specs = reformulation_specs,
                index_specs=index_specs,
                seg=seg,
                scale_ref=scale_ref,
                build_fn=build_scale_segments2,
          
            )
        
        # ----------------------------------------------------------------------
        # Height
        # ----------------------------------------------------------------------

        enable = 1
        if enable == 1:
            index_specs = [
          
            IndexSpec("nl", model.nl),
            IndexSpec("ns", model.ns),
            IndexSpec("nr1", model.nr1),
            IndexSpec("nr2", model.nr2),
        ]
  
            add_segmented_variable(
                model=model,
                prefix="H",
                #reformulation_specs = reformulation_specs,
                index_specs=index_specs,
                seg=seg,
                scale_ref=scale_ref,
                build_fn=build_scale_segments2,
          
            )
            add_segmented_variable(
                model=model,
                prefix="D",
                #reformulation_specs = reformulation_specs,
                index_specs=index_specs,
                seg=seg,
                scale_ref=scale_ref,
                build_fn=build_scale_segments2,
              
            )

            index_specs = [   
                    IndexSpec("nf", model.nf),            
                    IndexSpec("nl", model.nl),
                    IndexSpec("ns", model.ns),
                    IndexSpec("nr1", model.nr1),
                    IndexSpec("nr2", model.nr2),
                ]

            add_segmented_variable(
                model=model,
                prefix="H_f",
                #reformulation_specs = reformulation_specs,
                index_specs=index_specs,
                seg=seg,
                scale_ref=scale_ref,
                build_fn=build_scale_segments2,
          
            )


  

        # ----------------------------------------------------------------------
        # Pressure drop
        # ----------------------------------------------------------------------
        enable = 1
        if enable == 1:

            index_specs = [
          
            IndexSpec("nl", model.nl),
            IndexSpec("ns", model.ns),
            IndexSpec("nr1", model.nr1),
            IndexSpec("nr2", model.nr2),
        ]

            add_segmented_variable(
                model=model,
                prefix="N_s",
                #reformulation_specs = reformulation_specs,
                index_specs=index_specs,
                seg=seg,
                scale_ref=scale_ref,
                build_fn=build_scale_segments2
           
            )

            add_segmented_variable(
                model=model,
                prefix="D_o",
                #reformulation_specs = reformulation_specs,
                index_specs=index_specs,
                seg=seg,
                scale_ref=scale_ref,
                build_fn=build_scale_segments2,
          
            )

            add_segmented_variable(
                model=model,
                prefix="k",
                #reformulation_specs = reformulation_specs,
                index_specs=index_specs,
                seg=seg,
                scale_ref=scale_ref,
                build_fn=build_scale_segments2
           
            )

            add_segmented_variable(
                model=model,
                prefix="delP",
                #reformulation_specs = reformulation_specs,
                index_specs=index_specs,
                seg=seg,
                scale_ref=scale_ref,
                build_fn=build_scale_segments2,
          
            )

       

            index_specs = [
            IndexSpec("nf", model.nf),
            IndexSpec("nl", model.nl),
            IndexSpec("ns", model.ns),
            IndexSpec("nr1", model.nr1),
            IndexSpec("nr2", model.nr2),
        ]
            add_segmented_variable(
                model=model,
                prefix="q_s",
                #reformulation_specs = reformulation_specs,
                index_specs=index_specs,
                seg=seg,
                scale_ref=scale_ref,
                build_fn=build_scale_segments2,
          
            )


           
        # ----------------------------------------------------------------------
        # d50
        # ----------------------------------------------------------------------

        enable = 1
        if enable == 1:
            index_specs = [
            IndexSpec("nf", model.nf),
            IndexSpec("nl", model.nl),
            IndexSpec("ns", model.ns),
            IndexSpec("nr1", model.nr1),
            IndexSpec("nr2", model.nr2),
        ]

            add_segmented_variable(
                model=model,
                prefix="d50",
                #reformulation_specs = reformulation_specs,
                index_specs=index_specs,
                seg=seg,
                scale_ref=scale_ref,
                build_fn=build_scale_segments2,
              
            )

        # ----------------------------------------------------------------------
        # d2 and d98
        # ----------------------------------------------------------------------

        enable = 1
        if enable == 1:
            index_specs = [
            IndexSpec("nf", model.nf),
            IndexSpec("nl", model.nl),
            IndexSpec("ns", model.ns),
            IndexSpec("nr1", model.nr1),
            IndexSpec("nr2", model.nr2),
        ]

            add_segmented_variable(
                model=model,
                prefix="d2",
                #reformulation_specs = reformulation_specs,
                index_specs=index_specs,
                seg=seg,
                scale_ref=scale_ref,
                build_fn=build_scale_segments2,
              
            )

            add_segmented_variable(
                model=model,
                prefix="d98",
                #reformulation_specs = reformulation_specs,
                index_specs=index_specs,
                seg=seg,
                scale_ref=scale_ref,
                build_fn=build_scale_segments2,
              
            )

        # ----------------------------------------------------------------------
        # Separation extent
        # ----------------------------------------------------------------------

        index_specs = [
            IndexSpec("np", model.np),
            IndexSpec("nf", model.nf),
            IndexSpec("nl", model.nl),
            IndexSpec("ns", model.ns),
            IndexSpec("nr1", model.nr1),
            IndexSpec("nr2", model.nr2),
        ]

        enable = 1
        if enable == 1:

            add_segmented_variable(
                model=model,
                prefix="Fs2_term12",
                #reformulation_specs = reformulation_specs,
                index_specs=index_specs,
                seg=seg,
                scale_ref=scale_ref,
                build_fn=build_scale_segments2,             
            )

            add_segmented_variable(
                model=model,
                prefix="Fs2_term11",
                #reformulation_specs = reformulation_specs,
                index_specs=index_specs,
                seg=seg,
                scale_ref=scale_ref,
                build_fn=build_scale_segments2,             
            )

            add_segmented_variable(
                model=model,
                prefix="Fs2_term1",
                #reformulation_specs = reformulation_specs,
                index_specs=index_specs,
                seg=seg,
                scale_ref=scale_ref,
                build_fn=build_scale_segments2,             
            )

            add_segmented_variable(
                model=model,
                prefix="Fs2_term2",
                #reformulation_specs = reformulation_specs,
                index_specs=index_specs,
                seg=seg,
                scale_ref=scale_ref,
                build_fn=build_scale_segments2,             
            )

            add_segmented_variable(
                model=model,
                prefix="Fs2",
                #reformulation_specs = reformulation_specs,
                index_specs=index_specs,
                seg=seg,
                scale_ref=scale_ref,
                build_fn=build_scale_segments2,             
            )


        # ----------------------------------------------------------------------
        # mc - amount of sand carried
        # ----------------------------------------------------------------------
        enable = 1
        if enable == 1:
            index_specs = [
            IndexSpec("np", model.np),
            IndexSpec("nf", model.nf),
            IndexSpec("nl", model.nl),
            IndexSpec("ns", model.ns),
            IndexSpec("nr1", model.nr1),
            IndexSpec("nr2", model.nr2),
        ]

            add_segmented_variable(
                model=model,
                prefix="Fc2",
                #reformulation_specs = reformulation_specs,
                index_specs=index_specs,
                seg=seg,
                scale_ref=scale_ref,
                build_fn=build_scale_segments2,             
            )

            add_segmented_variable(
                model=model,
                prefix="mc2",
                #reformulation_specs = reformulation_specs,
                index_specs=index_specs,
                seg=seg,
                scale_ref=scale_ref,
                build_fn=build_scale_segments2,             
            )

            add_segmented_variable(
                model=model,
                prefix="Fs23",
                #reformulation_specs = reformulation_specs,
                index_specs=index_specs,
                seg=seg,
                scale_ref=scale_ref,
                build_fn=build_scale_segments2,             
            )

            add_segmented_variable(
                model=model,
                prefix="mpT",
                #reformulation_specs = reformulation_specs,
                index_specs=index_specs,
                seg=seg,
                scale_ref=scale_ref,
                build_fn=build_scale_segments2,             
            )

            add_segmented_variable(
                model=model,
                prefix="me",
                #reformulation_specs = reformulation_specs,
                index_specs=index_specs,
                seg=seg,
                scale_ref=scale_ref,
                build_fn=build_scale_segments2,             
            )

            add_segmented_variable(
                model=model,
                prefix="mp",
                #reformulation_specs = reformulation_specs,
                index_specs=index_specs,
                seg=seg,
                scale_ref=scale_ref,
                build_fn=build_scale_segments2,
                
            )

        

        # ----------------------------------------------------------------------
        # dp_avg for erosion extent
        # ----------------------------------------------------------------------

        enable = 1
        if enable == 1:
            index_specs = [
            IndexSpec("nl", model.nl),
            IndexSpec("ns", model.ns),
            IndexSpec("nr1", model.nr1),
            IndexSpec("nr2", model.nr2),
            ]

            add_segmented_variable(
                model=model,
                prefix="dp_avg",
                #reformulation_specs = reformulation_specs,
                index_specs=index_specs,
                seg=seg,
                scale_ref=scale_ref,
                build_fn=build_scale_segments2,
              
            )
            add_segmented_variable(
                model=model,
                prefix="ms",
                #reformulation_specs = reformulation_specs,
                index_specs=index_specs,
                seg=seg,
                scale_ref=scale_ref,
                build_fn=build_scale_segments2,
               
            )


          

            index_specs = [
                IndexSpec("np", model.np),
                IndexSpec("nf", model.nf),                   
                IndexSpec("nl", model.nl),          
                IndexSpec("ns", model.ns), 
                IndexSpec("nr1", model.nr1),
                IndexSpec("nr2", model.nr2),
            ]

            add_segmented_variable(
                model=model,
                prefix="frac_p",
                #reformulation_specs = reformulation_specs,
                index_specs=index_specs,
                seg=seg,
                scale_ref=scale_ref,
                build_fn=build_scale_segments2,
                
                )

           

            add_segmented_variable(
                model=model,
                prefix="ms_p",
                #reformulation_specs = reformulation_specs,
                index_specs=index_specs,
                seg=seg,
                scale_ref=scale_ref,
                build_fn=build_scale_segments2,
                
            )

            
        # ----------------------------------------------------------------------
        # Erosion extent
        # ----------------------------------------------------------------------

        index_specs = [
            IndexSpec("nl", model.nl),
            IndexSpec("ns", model.ns),
            IndexSpec("nr1", model.nr1),
            IndexSpec("nr2", model.nr2),
        ]

        enable =1
        if enable == 1:

            add_segmented_variable(
                model=model,
                prefix="erosion",
                #reformulation_specs = reformulation_specs,
                index_specs=index_specs,
                seg=seg,
                scale_ref=scale_ref,
                build_fn=build_scale_segments2,
              
            )

            add_segmented_variable(
                model=model,
                prefix="N_r",
                #reformulation_specs = reformulation_specs,
                index_specs=index_specs,
                seg=seg,
                scale_ref=scale_ref,
                build_fn=build_scale_segments2,
              
            )


        # ----------------------------------------------------------------------
        # Equipment cost
        # ----------------------------------------------------------------------

        index_specs = [
            IndexSpec("nl", model.nl),
            IndexSpec("ns", model.ns),
            IndexSpec("nr1", model.nr1),
            IndexSpec("nr2", model.nr2),
        ]

        enable = 1
        if enable == 1:

            

            add_segmented_variable(
                model=model,
                prefix="cost",
                #reformulation_specs = reformulation_specs,
                index_specs=index_specs,
                seg=seg,
                scale_ref=scale_ref,
                build_fn=build_scale_segments2,
               
            )

            add_segmented_variable(
                model=model,
                prefix="cost_o",
                #reformulation_specs = reformulation_specs,
                index_specs=index_specs,
                seg=seg,
                scale_ref=scale_ref,
                build_fn=build_scale_segments2,
               
            )

        # ----------------------------------------------------------------------
        # Accumulation
        # ----------------------------------------------------------------------

       

        enable = 1
        if enable == 1:

            
            index_specs = [
            IndexSpec("nl", model.nl),
            IndexSpec("ns", model.ns),
            IndexSpec("nr1", model.nr1),
            IndexSpec("nr2", model.nr2), ]

            add_segmented_variable(
                model=model,
                prefix="void_1",
                #reformulation_specs = reformulation_specs,
                index_specs=index_specs,
                seg=seg,
                scale_ref=scale_ref,
                build_fn=build_scale_segments2,
              
            )            

            add_segmented_variable(
                model=model,
                prefix="void",
                #reformulation_specs = reformulation_specs,
                index_specs=index_specs,
                seg=seg,
                scale_ref=scale_ref,
                build_fn=build_scale_segments2,
               
            )

            add_segmented_variable(
                model=model,
                prefix="acc_h",
                #reformulation_specs = reformulation_specs,
                index_specs=index_specs,
                seg=seg,
                scale_ref=scale_ref,
                build_fn=build_scale_segments2,
               
            )

            


    # ----------------------------------------------------------------------
    # Bounds for objectives
    # ----------------------------------------------------------------------
    dp = data['dp']
    enable = value(model.enable_bounds)
    if enable == 1:
        import os

        
        if model.option == 1 or model.option == 0:
            if value(model.obj_select) == 16:
                logfile = os.path.join(log_dir,f"{filename}_I{o2}_I{o3}_MILP_{seg:.0f}.log")
            else:
                logfile = os.path.join(log_dir, f"{filename}_MILP_{seg:.0f}.log")

            #model.o_lb = Param( initialize= read_var_from_log(logfile, f"o") 
            model.o_lb = Param( initialize= read_var_from_log(logfile, f"Lower bound")
            )

            
            if seg >= 2:

                model.o_ub = Param( initialize= o_ub)# read_var_from_log(logfile, f"o"))


        if model.option == 2 and seg >= 2:
            if value(model.obj_select) == 16:
                logfile = os.path.join(log_dir,f"{filename}_I{o2}_I{o3}_MILP_{prev_seg:.0f}.log")
            else:
                logfile = os.path.join(log_dir, f"{filename}_MILP_{prev_seg:.0f}.log")

            #model.o_lb = Param( initialize= read_var_from_log(logfile, f"o")
            model.o_lb = Param( initialize= read_var_from_log(logfile, f"Lower bound")
            )
            

            model.o_ub = Param( initialize= o_ub)#read_var_from_log(logfile, f"o"))
            # print("test")
            # print(value(model.o_lb))

        # if model.option == 1:


        #     binaries = read_binary_from_store("b")           
        #     model.b_fix = Param( model.nl, model.ns, initialize=lambda m, nl, ns: binaries.get((nl, ns), 0),)

        #     binaries = read_binary_from_store("z_i")           
        #     model.z_i_fix = Param( model.nf, model.nl, model.ns2, model.ns, initialize=lambda m, nf,nl, ns2,ns: binaries.get((nf,nl,ns2, ns), 0),)


        #     binaries = read_binary_from_store("b_np2_f")
        #     model.b_np2_f_fix = Param( model.np, model.nf, model.nl, model.ns, initialize=lambda m, np, nf, nl, ns: binaries.get((np,nf,nl, ns), 0),)

        #     binaries = read_binary_from_store("b_np1_f")
        #     model.b_np1_f_fix = Param( model.np, model.nf, model.nl, model.ns, initialize=lambda m, np, nf, nl, ns: binaries.get((np,nf,nl, ns), 0),)

        #     binaries = read_binary_from_store("b_np4_f")
        #     model.b_np4_f_fix = Param( model.np, model.nf, model.nl, model.ns, initialize=lambda m, np, nf, nl, ns: binaries.get((np,nf,nl, ns), 0),)

        #     binaries = read_binary_from_store("b_np3_f")
        #     model.b_np3_f_fix = Param( model.np, model.nf, model.nl, model.ns, initialize=lambda m, np, nf, nl, ns: binaries.get((np,nf,nl, ns), 0),)


        #     fix = read_variable_from_store("D", default={})
        #     model.D_fix = Param( model.nl, model.ns, initialize=lambda m, nl, ns: fix.get((nl, ns), 0),)


        #     fix = read_variable_from_store("frac", default={})
        #     model.frac_fix = Param(model.nw, model.nl, model.ns, initialize=lambda m, nw,nl, ns: fix.get((nw,nl, ns), 0),)

        #     fix = read_variable_from_store("frac_i", default={})
        #     model.frac_i_fix =Param( model.nf, model.nl, model.ns2, model.ns, initialize=lambda m, nf,nl, ns2,ns: binaries.get((nf,nl,ns2, ns), 0),)
            
        #     fix = read_variable_from_store("N_r", default={})
        #     model.N_r_fix = Param( model.nl, model.ns, initialize=lambda m, nl, ns: fix.get((nl, ns), 0),)

        #     fix = read_variable_from_store("cost", default={})
        #     model.cost_fix = Param( model.nl, model.ns, initialize=lambda m, nl, ns: fix.get((nl, ns), 0),)

       
        #print(fix)