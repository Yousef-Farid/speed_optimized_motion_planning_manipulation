## Install
- CPLEX 22.1.1.0
  
  
## Run Python Files

Run the following command to extract the throwing configuration:

```bash 
python object_throwing_Scurve.py
```

Run the following command to solve trajectory planning in the presence of obstacle:

```bash 
python trajectpry_planning_OA.py
```

## Run C++ Files

To extract the optimal velocity profile for object throwing, run:

```bash 
g++ -fdiagnostics-color=always  -I/home/darco/cplex_studio/concert/include  -I/home/darco/cplex_studio/cplex/include  -I/usr/include/eigen3  -I/usr/include/python3.8  -L/home/darco/cplex_studio/cplex/lib/x86-64_linux/static_pic  -L/home/darco/cplex_studio/concert/lib/x86-64_linux/static_pic  -g LP_throwing.cpp MassMatrix.cpp CoriolisMatrix.cpp GravityVector.cpp FrictionTorque.cpp  -o output_file -lconcert -lilocplex -lcplex -lpython3.8 -lm -lpthread -ldl
```

To extract the optimal velocity profile for object pick-place, run:

```bash 
g++ -fdiagnostics-color=always  -I/home/darco/cplex_studio/concert/include  -I/home/darco/cplex_studio/cplex/include  -I/usr/include/eigen3  -I/usr/include/python3.8  -L/home/darco/cplex_studio/cplex/lib/x86-64_linux/static_pic  -L/home/darco/cplex_studio/concert/lib/x86-64_linux/static_pic  -g LP_AO.cpp MassMatrix.cpp CoriolisMatrix.cpp GravityVector.cpp FrictionTorque.cpp  -o output_file -lconcert -lilocplex -lcplex -lpython3.8 -lm -lpthread -ldl
```



## Simulation in Gazebo 

Run the following command to see the object throwing results in Gazebo: 

```bash 
roslaunch optimization_paper throwing.launch
```

Run the following command to see the object pick-place with obstacle avoidance results in Gazebo: 

```bash 
roslaunch optimization_paper PP_OA.launch
```
