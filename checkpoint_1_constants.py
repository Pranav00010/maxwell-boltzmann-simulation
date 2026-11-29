import math 

boltzmannConstant = 1.380649E-23
avogadroConstant = 6.022E23
mass = (127/avogadroConstant)/1000
initialTemperature = 293.15
timeStep = 50E-6

initialSpeed = math.sqrt(3*boltzmannConstant*initialTemperature/mass)

print("Starting speed :", round(initialSpeed, 1), "m/s")
print("1/2mv^2 :", 0.5*mass*initialSpeed**2,"J")
print("3/2kt :",1.5*boltzmannConstant*initialTemperature,"J")
print("Distance moved in one time step:",timeStep*initialSpeed,"m")