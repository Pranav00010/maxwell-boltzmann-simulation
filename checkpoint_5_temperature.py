import math
from matplotlib import pyplot as plt
import numpy as np
import random

random.seed(0) 
plt.style.use("dark_background")

boltzmannConstant = 1.380649E-23
avogadroConstant = 6.022E23
mass = (127/avogadroConstant)/1000
initialTemperature = 293.15
timeStep = 50E-6

numberOfParticles = 20
box = 2.0
half = box/2
radiusOfParticles = 0.04
stepsPerFrame = 5
nFrames = 2400 

initialSpeed = math.sqrt(3*boltzmannConstant*initialTemperature/mass)

x = []
y = []
vx = []
vy = []
for i in range(numberOfParticles):
    x.append(random.uniform(-half + radiusOfParticles, half - radiusOfParticles))
    y.append(random.uniform(-half + radiusOfParticles, half - radiusOfParticles))
    angle = random.uniform(0,2*math.pi)
    vx.append(initialSpeed*math.cos(angle))
    vy.append(initialSpeed*math.sin(angle))

colors = ["blue"] * numberOfParticles
colors[0] = "red"
colors[2] = "orange"
colors[3] = "yellow"
colors[4] = "green"



def moveParticles():
    for i in range(numberOfParticles):
        x[i] = x[i] + vx[i] * timeStep
        y[i] = y[i] + vy[i] * timeStep

def bounceOffWalls():
    for i in range(numberOfParticles):
        if x[i] > half - radiusOfParticles:
            vx[i] = -abs(vx[i])
        if x[i] < -half + radiusOfParticles:
            vx[i] = abs(vx[i])
        if y[i] > half - radiusOfParticles:
            vy[i] = -abs(vy[i])
        if y[i] < -half + radiusOfParticles:
            vy[i] = abs(vy[i])

def handleCollisions():
    touchingSquared = (2*radiusOfParticles)**2
    for i in range(numberOfParticles):
        for j in range(i+1, numberOfParticles):
            differenceInDistanceX = x[i] - x[j]
            differenceInDistanceY = y[i] - y[j]
            gapSquared = (differenceInDistanceX)**2 + (differenceInDistanceY)**2
            if gapSquared <= touchingSquared:
                differenceInVelocityX = vx[i] - vx[j]
                differenceInVelocityY = vy[i] - vy[j]

                approach = differenceInVelocityX * differenceInDistanceX + differenceInVelocityY * differenceInDistanceY

                if approach < 0:
                    share = approach/gapSquared
                    vx[i] = vx[i] - share * differenceInDistanceX
                    vy[i] = vy[i] - share * differenceInDistanceY
                    vx[j] = vx[j] + share * differenceInDistanceX
                    vy[j] = vy[j] + share * differenceInDistanceY

def averageEnergy():
    totalEnergy = 0
    for i in range(numberOfParticles):
        speedSquared = vx[i]**2 + vy[i]**2
        totalEnergy = totalEnergy + 0.5 * mass * speedSquared
    return totalEnergy/numberOfParticles

def temperature():
    return (2/3)*averageEnergy()/boltzmannConstant



plt.ion()
fig, ax = plt.subplots(figsize = (10, 5))

ax.set_xlim(-half,half)
ax.set_ylim(-half,half)

ax.set_aspect("equal")

dots = ax.scatter(x,y,s=200,c=colors)
temperatureText = ax.text(0.97,0.97,"",ha = "right", va = "top")

for frame in range(nFrames):
    if not plt.fignum_exists(fig.number):
        break
    for step in range(stepsPerFrame):
        bounceOffWalls()
        handleCollisions()
        moveParticles()
        
    dots.set_offsets(np.column_stack((x,y)))
    temperatureText.set_text(str(round(temperature(),2))+"K")

    plt.pause(0.01)

plt.ioff()
plt.show()

print("Starting speed :", round(initialSpeed, 1), "m/s")
print("1/2mv^2 :", 0.5*mass*initialSpeed**2,"J")
print("3/2kt :",1.5*boltzmannConstant*initialTemperature,"J")
print("Distance moved in one time step:",timeStep*initialSpeed,"m")