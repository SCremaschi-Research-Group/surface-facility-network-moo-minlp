import numpy 
numpy.float_ = numpy.float64
numpy.complex_ = numpy.complex128
import sys
from pyomo.opt import SolutionStatus, TerminationCondition as TC
from pyomo.opt import SolverFactory, ProblemFormat
import os
from pyomo.environ import *
from pyomo.environ import Var, value

import time
import pandas as pd
from itertools import product, chain
import argparse
import importlib

from model_core import create_model #Set, variable and objective function definitions
from parameters_design import load_parameters #Design parameters
from parameters_reformulation import load_parameters3  # Reformulation parameters/ bounds
from var_store import store_variable # Store variable values
from constraint import add_constraints # Model constraints

sys.path.append(r'C:\path\to\GAMS\win64\24.8\apifiles\Python\api_36\gams') #GAMS path for Windows
sys.path.append(r'C:\path\to\gams\apifiles\Python\gams')

# 
parser = argparse.ArgumentParser()
parser.add_argument("--ep1", type=float, required=True)
parser.add_argument("--ep2", type=float, required=True)
parser.add_argument("--ep3", type=float, required=True)
parser.add_argument("--p3", type=float, required=True)
parser.add_argument("--p4", type=float, required=True)
parser.add_argument("--it", type=float, required=True)
parser.add_argument("--dp", type=float, required=True)
parser.add_argument("--loc", type=int, required=True)
parser.add_argument("--case", type=int, required=True)
args = parser.parse_args()

ep1 = args.ep1
ep2 = args.ep2
ep3 = args.ep3
p3 = args.p3
p4 = args.p4
it = args.it
dp = args.dp
loc = args.loc
case = args.case



module = importlib.import_module(f"parameters_well{case}")
load_parameters2 = module.load_parameters2

# Optimality gap, 

baron_gap = 0
reform_gap = 5 # in %
no_of_segments = 15
seg_inc = 2
disable_reform = 0 # 1 for disable
enable_bounds = 1 * (1-disable_reform) #1 to enable #disabled if reformulation is disabled

dp_lb = int(dp)
dp_ub = int(dp)
dp_lb2 = 20
dp_ub2 = 10
no_obj=16
def append_timing_to_excel(record, excel_file):
    df_new = pd.DataFrame([record])

    if os.path.exists(excel_file):
        df_existing = pd.read_excel(excel_file)
        df_all = pd.concat([df_existing, df_new], ignore_index=True)
    else:
        df_all = df_new

    df_all.to_excel(excel_file, index=False)
obj = {}
from collections import defaultdict

obj41 = defaultdict(lambda: [100000, 100000,100000])
for multiobj in range (int(p3),int(p4)):
    for dp in chain(range(dp_lb, dp_ub+1,1), range(dp_lb2, dp_ub2+10,10)):

      

        obj_bounds = {}
        for i in range (1,4):
            for j in range (1,no_obj+1):
                obj_bounds[i,j] = 100000
        
    
        if multiobj == 0:
            o1_lb = 1
            o1_ub = no_obj-1
        if multiobj == 1:
            o1_lb = no_obj
            o1_ub = no_obj
        for o1 in range (o1_lb,o1_ub+1):

            #Initializations

            seg_o_lb = {}
            seg_o_ub = {}

            seg_o_lb = {(i,j): 100000 for i in range(1,4) for j in range(1,no_of_segments+1)}
            seg_o_ub = {(i,j): 100000 for i in range(1,4) for j in range(1,no_of_segments+1)}

            obj[dp,1,o1] = 100000  #bounds for multiobj optimization
            obj[dp,2,o1] = 100000
            obj[dp,3,o1] = 100000

            
            filename = f"o{o1}"
            folder_name = f"test{case}_Q{dp}"
            if loc == 1:
                log_dir = rf"D:\Facilities_network_optimization\Codes_and_files\separator_network\{folder_name}\{filename}"
            else:
                log_dir = rf"/home/pzs0074/separator_network/{folder_name}/{filename}"
                
            # Create folder if it does not exist
            os.makedirs(log_dir, exist_ok=True)
            excel_file = os.path.join(log_dir, rf"Solution_time_{filename}.xlsx")

            if o1 <= no_obj-1:
                o2_b = 1
                o3_b = 1
            else:
                o2_b = 1 #1
                o3_b = 1
            print(f"\nQ: {dp}")
            print(f"OBJ: {o1}")
            o4_loop_break = 0
            obj4={}
            
            for o2, o3 in product(  range(int(it),int(it)+1),#range( 1, o2_b +1),
                    range(o3_b, 0,-1)):
                obj4[o2,o3] = 100000

                if o3 == o3_b:
                    o4_loop_break = 0
                if o3 <= o3_b -1:
                    print(obj4)
                    if obj4[o2,o3+1] == 100000: #o4_loop_break == 1:
                        obj4[o2,o3] = 100000
                        continue
                
                if o1<=no_obj-1:
                    decomp_lb = 0
                    decomp_ub = 1
                else:
                    decomp_lb = 0
                    decomp_ub = 1
                for decomp in range (decomp_lb,decomp_ub):
                    #Initializations

                    if decomp <= 1:
                        o_ub2_decomp = 100000  
                    if decomp >= 2:
                        if min(o_ub21,o_ub22, o_ub23) <= o_ub2_decomp:
                            o_ub2_decomp =min(o_ub21,o_ub22,o_ub23)
                        else:
                            o_ub2_decomp = o_ub2_decomp


                    o_lb= 0
                    o_ub= 100000  
                    o_ub21= 100000
                    o_ub22= 100000
                    o_ub23= 100000


                    if o1 ==1 or o1 == 6 or o1 ==11:
                        obj_bounds[1,o1] = 100000  
                        obj_bounds[2,o1] = 100000  
                        obj_bounds[3,o1] = 100000 
                   

                    if o1 ==2 or o1 ==4:
                        obj_bounds[1,o1] = obj[dp,1,1]
                        obj_bounds[2,o1] = 100000  
                        obj_bounds[3,o1] = 100000
                    
                    if o1 ==3:
                        obj_bounds[1,o1] = min(obj[dp,1,2],obj[dp,1,1])
                        obj_bounds[2,o1] = obj[dp,2,2] 
                        obj_bounds[3,o1] = 100000

                    if o1 ==5:
                        obj_bounds[1,o1] = min(obj[dp,1,4], obj[dp,1,1])
                        obj_bounds[2,o1] = 100000 
                        obj_bounds[3,o1] = obj[dp,3,4]

                  
                    if o1 ==7 or o1 ==9:
                        obj_bounds[1,o1] = 100000
                        obj_bounds[2,o1] = obj[dp,2,6]  
                        obj_bounds[3,o1] = 100000
                    
                    if o1 ==8:
                        obj_bounds[1,o1] = 100000
                        obj_bounds[2,o1] = min(obj[dp,2,7] , obj[dp,2,6])
                        obj_bounds[3,o1] = obj[dp,3,7]

                    if o1 ==10:
                        obj_bounds[1,o1] = obj[dp,1,9]
                        obj_bounds[2,o1] = min(obj[dp,2,9], obj[dp,2,6])
                        obj_bounds[3,o1] = 100000

                    if o1 ==12 or o1 ==14:
                        obj_bounds[1,o1] = 100000
                        obj_bounds[2,o1] = 100000  
                        obj_bounds[3,o1] = obj[dp,3,11]
                    
                    if o1 ==13:
                        obj_bounds[1,o1] = obj[dp,1,12] 
                        obj_bounds[2,o1] = 100000  
                        obj_bounds[3,o1] = min(obj[dp,3,12],obj[dp,3,11])

                    if o1 ==15:
                        obj_bounds[1,o1] = 100000 
                        obj_bounds[2,o1] = obj[dp,2,14]
                        obj_bounds[3,o1] = min(obj[dp,3,14],obj[dp,3,11])


                    if o1 == 16:
                        # print(obj)

                        # o2 = 4
                        # o3 = 5
                        

                        enable = 1
                        if enable == 1:
                            # obj_bound1_max = max(obj[dp,3,o] for o in range (1,4))# for dp in chain(range(dp_lb, dp_ub+1,1), range(dp_lb2, dp_ub2+10,10)))
                            # obj_bound1_min = min(obj[dp,3,o] for o in range (1,4))# for dp in chain(range(dp_lb, dp_ub+1,1), range(dp_lb2, dp_ub2+10,10)))


                            # obj_bound2_max = max(obj[dp,2,o] for o in range (1,4))# for dp in chain(range(dp_lb, dp_ub+1,1), range(dp_lb2, dp_ub2+10,10)))
                            # obj_bound2_min = min(obj[dp,2,o] for o in range (1,4))# for dp in chain(range(dp_lb, dp_ub+1,1), range(dp_lb2, dp_ub2+10,10)))


                            # # #Linear segmentation to generate epsilon constraints 
                            # # obj_bound1 = obj_bound1_min + (obj_bound1_max - obj_bound1_min) / (o2_b-1) * (o2 -1)
                            # # obj_bound2 = obj_bound2_min + (obj_bound2_max - obj_bound2_min) / (o3_b-1) * (o3 -1)

                            # #Logarithmic segmentation to generate epsilon constraints 
                            # obj_bound1 = obj_bound1_min * (obj_bound1_max / obj_bound1_min) ** ((o2 -1)/(o2_b-1))
                            # obj_bound2 = obj_bound2_min * (obj_bound2_max / obj_bound2_min) ** ((o3 -1)/(o3_b-1))
                        
                            


                            # obj_bound1 = float(numpy.clip(res.x[0], obj_bound1_min, obj_bound1_max))
                            # obj_bound2 = float(numpy.clip(res.x[1], obj_bound2_min, obj_bound2_max))

                            

                            # parser = argparse.ArgumentParser()
                            # parser.add_argument("--ep1", type=float, required=True)
                            # parser.add_argument("--ep2", type=float, required=True)
                            # args = parser.parse_args()

                            # ep1 = args.ep1
                            # ep2 = args.ep2

                            obj_bounds[1,o1] = ep1
                            obj_bounds[2,o1] = ep2
                            obj_bounds[3,o1] = ep3

                            print("Received ep1 =", ep2)
                            print("Received ep2 =", ep3)

                            # use ep1 and ep2 as epsilon bounds inside the model


                            print(f"\nQ: {dp}")
                            print(f"I{o2}_I{o3}")
                            print(obj_bounds[2,o1])
                            print(obj_bounds[3,o1])
                            # print(decomp)
                            # print(o_ub2_decomp)
                    break_loop = 0

            

                    
                
                    gap ={}
                    global seg
                    for seg in range (1,no_of_segments+seg_inc+1,seg_inc):
                        # print(f"o_lb:{o_lb}")
                        # print(f"o_ub:{o_ub}")
                        # print(f"o_lb21:{o_ub21}")
                        # print(f"o_ub22:{o_ub22}")
                        

                        if break_loop == 1:
                            break
                        start = time.perf_counter()

                                            
                        formulation_milp_time = 0
                        milp_solution_time = 0
                        formulation_minlp_time = 0
                        minlp_solution_time1 = 0
                        minlp_solution_time2 = 0
                        minlp_solution_time3 = 0
                        if seg >=2:
                            
                            print(f"seg: {seg-seg_inc}")
                            print(o_lb)
                            print(o_ub)
                            
                            seg_o_lb[seg_scheme,seg-seg_inc] = o_lb
                            seg_o_ub[seg_scheme,seg-seg_inc]  = o_ub
                            obj4[o2,o3] = o_ub
                            # print("obj4")
                            # print(obj4)
                        
                            if o_ub == 0:
                                gap[seg-seg_inc] = 0
                            
                            else:
                                gap[seg-seg_inc] = round((o_ub - o_lb) / o_ub*100,2)
                            print(gap[seg-seg_inc])
                        
                            # print(min(seg_o_lb[i,seg-seg_inc] for i in range (1,4)))
                            # print(min(seg_o_ub[i,seg-seg_inc] for i in range (1,4)))
                            #1,3 
                            # if seg-seg_inc >= 9 and (  gap[seg-3 * seg_inc] - gap[seg-seg_inc] <= 0.1) and gap[seg-seg_inc] >= 95: #3 * seg_inc
                            #     o4_loop_break = 1
                            #     break
                            
                            
                            if o1 <= no_obj: #o1 <=4
                                if o_ub == 0:
                                    # seg_scheme_break = 1
                                    break

                                elif  round((o_ub - o_lb) / o_ub*100,2) <= reform_gap or (o_ub - o_lb) <= 0.01 or (seg-seg_inc) == no_of_segments: 
                                    # seg_scheme_break = 1
                                    
                                    break
                                else:
                                    seg_scheme_break = 0

                    
                        for solv_opt in range (2-disable_reform,0,-1):

                    
                            
                            seg_scheme_break = 0 
                            if solv_opt == 2:
                                seg_scheme_l = 2
                            else:

                                seg_scheme_l = 4
                            for seg_scheme in range (1,seg_scheme_l):
                                if solv_opt==2 and seg_scheme >= 3:
                                
                                    break
                                    
                                if seg_scheme_break == 1:
                                    
                                    break

                
                                
                                # ----------------------------------------------------------------------
                                # Network specifications
                                # ----------------------------------------------------------------------
                                

                                model_data = {
                                    'nwell': 2, # No. of wells
                                    'nsize': 2, # No. of sand particle sizes
                                    'nlayer': 3, # No. of network layers
                                    'nsep' : 2, # No. of facilities
                                    'option' : solv_opt, # 1 for MINLP model #2 for MILP
                                    'seg':seg,
                                    'obj':o1,
                                    'seg_inc': seg_inc,
                                    'e_b':enable_bounds,
                                    'dp':dp,
                                    'decomp':decomp
                                
                                }
                                # if break_loop == 1:
                                #     break
                                
                                

                                def main():
                                    global dp,formulation_milp_time, milp_solution_time, formulation_minlp_time, minlp_solution_time1,minlp_solution_time2, minlp_solution_time3,o_lb, o_ub,o_ub21,o_ub22,o_ub23, break_loop, seg,seg_o_lb,seg_o_ub,seg_o_lb_min,seg_o_ub_min,seg_scheme_break,o4_loop_break

                            
                                    start_r = time.perf_counter()
                                    model = create_model(model_data)

                            

                                    # Load parameters
                                    load_parameters2(model,model_data) # Well parameters
                                    load_parameters(model) # Design parameters           

                                    load_parameters3(model,filename,log_dir,model_data,o2,o3,o_ub, seg_scheme,decomp) # Reformulation parameters/ bounds
                                
                                    seg_o_lb_min = min(seg_o_lb[i,seg] for i in range (1,4))
                                    seg_o_ub_min = min(seg_o_ub[i,seg] for i in range (1,4))

                                    # Add constraints
                                    add_constraints(model,obj_bounds, seg_scheme, seg_o_lb_min, seg_o_ub_min,o_ub2_decomp,o1)

                                    
                                    if model.option == 1:
                                        formulation_minlp_time = formulation_minlp_time + time.perf_counter() - start_r
                                    else:
                                        formulation_milp_time = formulation_milp_time + time.perf_counter() - start_r

                                    
                                    # Solve
                                    if model.option == 1 : # or model.option ==2:
                                        start_MINLP = time.perf_counter()

                                        if model.option == 2:
                                            logfile = os.path.join(log_dir,rf"{filename}_MILP_{seg:.0f}.log")
                                        
                                        if model.option == 1 and seg_scheme ==1:
                                            logfile = os.path.join(log_dir,rf"{filename}_MINLP_{seg:.0f}.log")
                                        if model.option == 1 and seg_scheme ==2:
                                            logfile = os.path.join(log_dir,rf"{filename}_MINLP2_{seg:.0f}.log")
                                        if model.option == 1 and seg_scheme ==3:
                                            logfile = os.path.join(log_dir,rf"{filename}_MINLP3_{seg:.0f}.log")
                                    

                                        if o1 == no_obj and seg_scheme ==1:
                                            logfile = os.path.join(log_dir,f"{filename}_I{o2}_I{o3}_MINLP_{seg:.0f}.log")

                                        if o1 == no_obj and seg_scheme ==2:
                                            logfile = os.path.join(log_dir,f"{filename}_I{o2}_I{o3}_MINLP2_{seg:.0f}.log")
                                        if o1 == no_obj and seg_scheme ==3:
                                            logfile = os.path.join(log_dir,f"{filename}_I{o2}_I{o3}_MINLP3_{seg:.0f}.log")


                                        with open(logfile, "w") as log:
                                            # Redirect stdout and stderr
                                            old_stdout = sys.stdout
                                            old_stderr = sys.stderr
                                            sys.stdout = log
                                            sys.stderr = log

                                            try:
                                                enable = 0
                                                if enable == 1:

                                                    # solver = SolverFactory("gams") #, executable= 'C://GAMS//win64//24.8//gams.exe'
                                                    # results=solver.solve(model,solver='ipopt',keepfiles=True, tee=True,warmstart=True,add_options=["Option ResLim = 30; Option MIP = Cplex"])
                                                    
                                                    results = SolverFactory('ipopt', executable=r'C:\Users\pzs0074\AppData\Local\miniconda3\envs\research2\Library\bin\ipopt.exe').solve(model)
                                

                                                enable = 1
                                                if enable == 1:
                                                    solver = SolverFactory('baron')
                                                    solver.options['FirstLoc'] = 1
                                                    #solver.options['MaxTime'] = -1
                                                    solver.options['threads'] = 1
                                                    solver.options['MaxTime'] = 30
                                                    # solver.options['EpsR'] = baron_gap
                                                    if loc==0:
                                                        solver.options['CplexLibName'] = '/tools/cplex-20.10/cplex/bin/x86-64_linux/libcplex2010.so'
                                                    else:
                                                        solver.options['CplexLibName'] = 'C://Program Files//IBM//ILOG//CPLEX_Studio201//cplex//python//3.8//x64_win64//build//lib//cplex//_internal//cplex2010.dll'

                                                    results=solver.solve(model,keepfiles=True, tee=True )#,options=options
                                                
                                                model.solutions.store_to(results)
                                                # Print results
                                                print(results)

                                                
                                                

                                                tc = results.solver.termination_condition
                                                status = results.solution.status

                                                # Check feasibility
                                                if tc not in {TC.infeasible, TC.infeasibleOrUnbounded, TC.intermediateNonInteger}: #, TC.maxTimeLimit
                                                    if status == SolutionStatus.feasible or status == SolutionStatus.optimal:
                                                        # try:
                                                        if seg_scheme == 1:
                                                            o_ub21 = value(model.o)
                                                        if seg_scheme == 2:
                                                            o_ub22 = value(model.o)
                                                        if seg_scheme == 3:
                                                            o_ub23 = value(model.o)

                                                        # o_ub2 = value(model.o)
                                                        if value(model.o) <= o_ub:
                                                            o_ub = value(model.o)
                                                            seg_scheme_break = 0

                                            
                                                        else:
                                                            o_ub = o_ub
                                                            seg_scheme_break = 0

                                                        # Bounds for multiobj optimization

                                                        #if o1 <= no_obj-1 and value(model.o) <= obj[dp,o1,o1]:
                                                        if ((( o1 == 1 or o1 == 8 or o1 == 9 or o1 == 12 or o1 == 15  ) and value(model.o) <= obj[dp,1,o1])
                                                            or ((o1 == 2 or o1 == 5 or o1 ==6 or o1 == 13 or o1 == 14) and value(model.o) <= obj[dp,2,o1])
                                                            or ((o1 == 3 or o1 == 4 or o1 == 7 or o1 == 10 or o1 == 11) and value(model.o) <= obj[dp,3,o1])):
                                                            
                                                            obj[dp,1,o1] = value(model.Fc_T ) 
                                                            obj[dp,2,o1] = value(model.acc_h_max)
                                                            obj[dp,3,o1] = value(model.cost_T)

                                                        if o1 == no_obj and value(model.o) <= obj41[(dp,o2,o3)][0]:
                                                            obj41[(dp,o2,o3)][0] = value(model.Fc_T ) 
                                                            obj41[(dp,o2,o3)][1] = value(model.acc_h_max)
                                                            obj41[(dp,o2,o3)][2] = value(model.cost_T)

                                            

                                                        # except:
                                                        #     o_ub = o_ub
                                                        #     seg_scheme_break = 0
                                                    #print("here1")
                                                            
                                                else:
                                                    if o1 <= no_obj-1 :
                                                            
                                                        obj[dp,1,o1] = obj[dp,1,o1]
                                                        obj[dp,2,o1] = obj[dp,2,o1]
                                                        obj[dp,3,o1] = obj[dp,3,o1]
                                                    # print("obj41")
                                                    # print(obj41)
                                                    if seg_scheme == 1:
                                                        o_ub21 = 100000
                                                    if seg_scheme == 2:
                                                        o_ub22 = 100000
                                                    if seg_scheme == 3:
                                                        o_ub23 = 100000
                                                    seg_scheme_break = 0
                                                    if o1 == no_obj and obj41[(dp,o2,o3)][0] == 100000:
                                                        #obj4[o2,o3] = 100000
                                                        obj41[(dp,o2,o3)][0] = 100000
                                                        obj41[(dp,o2,o3)][1] = 100000
                                                        obj41[(dp,o2,o3)][2] = 100000
                                                        # print(o_ub)
                                                        # print(obj4)
                                                        # print(obj41)
                                                        # print("here2")

                                                # Also save model structure if you want
                                                #model.pprint()
                                            except Exception as solver_error:
                                                # BARON crash, missing solution, Pyomo solver error, etc.
                                                print(
                                                    "\nSolver failed for this DFO evaluation:",
                                                    repr(solver_error),
                                                )
                                                print("Assigning penalty and continuing the loop.\n")
                                            finally:
                                                # Restore terminal output
                                                sys.stdout = old_stdout
                                                sys.stderr = old_stderr
                                                
                                        if seg_scheme == 1:
                                            minlp_solution_time1 = minlp_solution_time1 + time.perf_counter() - start_MINLP
                                        if seg_scheme == 2:
                                            minlp_solution_time2 = minlp_solution_time2 + time.perf_counter() - start_MINLP
                                        if seg_scheme == 3:
                                            minlp_solution_time3 = minlp_solution_time3 + time.perf_counter() - start_MINLP



                                            
                                    if model.option == 2:
                                    
                                        start_MILP = time.perf_counter()
                                        logfile = os.path.join(log_dir,f"{filename}_MILP_{seg:.0f}.log")

                                        if o1 == no_obj:
                                            logfile = os.path.join(log_dir,f"{filename}_I{o2}_I{o3}_MILP_{seg:.0f}.log")

                                            

                                        with open(logfile, "w") as log:
                                            # Redirect stdout and stderr
                                            old_stdout = sys.stdout
                                            old_stderr = sys.stderr
                                            sys.stdout = log
                                            sys.stderr = log

                                            try:

                                                
                                                solver = SolverFactory("gurobi")
                                                solver.options["TimeLimit"] = 7200
                                                #solver.options["NodeLimit"] = 500000   # maximum nodes explored
                                                solver.options["MIPFocus"] = 1
                                                solver.options["Heuristics"] = 0.5
                                                solver.set_problem_format(ProblemFormat.mps)
                                            
                                                results = solver.solve(
                                                    model,
                                                    keepfiles=True,
                                                    tee=True,
                                                    #warmstart=True
                                                )

                                                model.solutions.store_to(results)

                                                print(results)
                                                
                                                tc = results.solver.termination_condition
                                                status = results.solver.status

                                                tc = results.solver.termination_condition

                                                if tc in [TC.optimal, TC.maxTimeLimit]:

                                                    if tc == TC.optimal:
                                                        new_lb = value(model.o)

                                                    elif tc == TC.maxTimeLimit:
                                                        new_lb = results.problem.lower_bound

                                                    if new_lb is not None and new_lb >= o_lb:
                                                        o_lb = new_lb

                                                    if tc  ==  TC.maxTimeLimit:
                                                        break_loop = 1

                                                    #Store all variables for MINLP initialization
                                                    def store_all_pyomo_variables(model):

                                                        for var in model.component_objects(Var, active=True):

                                                            varname = var.name

                                                            store_variable(model, varname)

                                                    store_all_pyomo_variables(model)
                                            
                                                elif tc in [TC.infeasible, TC.infeasibleOrUnbounded]:
                                                    o_lb = 0
                                                    o_ub = 100000
                                                    break_loop = 1
                                                    o4_loop_break = 1
                                                    # seg_scheme_break = 1

                                                else:
                                                    o_lb = 0
                                                    o_ub = 100000
                                                    break_loop = 1
                                                    o4_loop_break = 1
                                                    # seg_scheme_break = 1
                                            except:
                                                o_lb = 0
                                                o_ub = 100000
                                                break_loop = 1
                                                o4_loop_break = 1
                                                    # seg_scheme_break = 1

                                            

                                                # Also save model structure if you want
                                                #model.pprint()


                                            finally:
                                                # Restore terminal output
                                                sys.stdout = old_stdout
                                                sys.stderr = old_stderr
                                                

                                        # Print pyomo model in text file for debugging                                 
                                        # with open(f"run5_MILP_{seg:.0f}.txt", "w") as f:
                                        #     model.pprint(ostream=f)

                                        

                                        milp_solution_time = milp_solution_time + time.perf_counter() - start_MILP

                                        #o_lb = value(model.o)
                                    return (model,dp,
                                formulation_milp_time,
                                milp_solution_time,
                                formulation_minlp_time,
                                minlp_solution_time1, minlp_solution_time2,minlp_solution_time3,break_loop, seg_o_lb, seg_o_ub, seg_o_lb_min,seg_o_ub_min,seg_scheme_break, o_lb,o_ub,o_ub21,o_ub22,o_ub23
                            )

                            
                                if __name__ == "__main__":
                                    main()




                        iteration_time = time.perf_counter() - start

                        timing_record = {
                        # "ep2":o2,
                        # "ep2":o2,
                        "eval":o2,
                        "ep1_value":obj_bounds[1,o1],
                        "ep2_value":obj_bounds[2,o1],
                        "ep3_value":obj_bounds[3,o1],
                        "Iteration": seg,
                        "Formulation_MILP_time_s": formulation_milp_time,
                        "MILP_solution_time_s": milp_solution_time,
                        "Formulation_MINLP_time_s": formulation_minlp_time,
                        "MINLP_solution_time_s": minlp_solution_time1+minlp_solution_time2+minlp_solution_time3,
                        "Total_iteration_time_s": iteration_time,
                        "MILP":o_lb,
                        "MINLP":min(o_ub21,o_ub22,o_ub23)
                        }
                        append_timing_to_excel(timing_record, excel_file)


    #print(obj)

import pickle
# print(obj41)
with open("obj_data.pkl", "wb") as f:
    pickle.dump({"obj": obj, "dp": dp,"obj41": dict(obj41),"obj_bounds":dict(obj_bounds)}, f)

print( dict(obj41))