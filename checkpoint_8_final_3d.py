import math
from matplotlib import pyplot as plt
import numpy as np
import random

random.seed(0) 
plt.style.use("dark_background")

boltzmannConstant = 1.380649E-23
avogadroConstant = 6.022E23
mass = (131.3/avogadroConstant)/1000
initialTemperature = 293.15
timeStep = 50E-6

numberOfParticles = 100
box = 1.0
half = box/2
radiusOfParticles = 0.02
stepsPerFrame = 5
nFrames = 2400 

initialSpeed = math.sqrt(3*boltzmannConstant*initialTemperature/mass)

x = []
y = []
z = []
vx = []
vy = []
vz = []
for i in range(numberOfParticles):
    x.append(random.uniform(-half + radiusOfParticles, half - radiusOfParticles))
    y.append(random.uniform(-half + radiusOfParticles, half - radiusOfParticles))
    z.append(random.uniform(-half + radiusOfParticles, half - radiusOfParticles))
    while True:
        dx = random.uniform(-1,1)
        dy = random.uniform(-1,1)
        dz = random.uniform(-1,1)
        lengthSquared = dx**2 + dy**2 + dz**2
        if 0 < lengthSquared <=1:
            break
    length = math.sqrt(lengthSquared)
    vx.append(initialSpeed*dx/length)
    vy.append(initialSpeed*dy/length)
    vz.append(initialSpeed*dz/length)

colors = ["blue"] * numberOfParticles
colors[0] = "red"
colors[2] = "orange"
colors[3] = "yellow"
colors[4] = "green"

def moveParticles():
    for i in range(numberOfParticles):
        x[i] = x[i] + vx[i] * timeStep
        y[i] = y[i] + vy[i] * timeStep
        z[i] = z[i] + vz[i] * timeStep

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
        if z[i] > half - radiusOfParticles:
            vz[i] = -abs(vz[i])
        if z[i] < -half + radiusOfParticles:
            vz[i] = abs(vz[i])

def handleCollisions():
    touchingSquared = (2*radiusOfParticles)**2
    for i in range(numberOfParticles):
        for j in range(i+1, numberOfParticles):
            differenceInDistanceX = x[i] - x[j]
            differenceInDistanceY = y[i] - y[j]
            differenceInDistanceZ = z[i] - z[j]
            gapSquared = (differenceInDistanceX)**2 + (differenceInDistanceY)**2 + (differenceInDistanceZ)**2
            if gapSquared <= touchingSquared:
                differenceInVelocityX = vx[i] - vx[j]
                differenceInVelocityY = vy[i] - vy[j]
                differenceInVelocityZ = vz[i] - vz[j]

                approach = differenceInVelocityX * differenceInDistanceX + differenceInVelocityY * differenceInDistanceY + differenceInVelocityZ*differenceInDistanceZ

                if approach < 0:
                    share = approach/gapSquared
                    vx[i] = vx[i] - share * differenceInDistanceX
                    vy[i] = vy[i] - share * differenceInDistanceY
                    vz[i] = vz[i] - share * differenceInDistanceZ

                    vx[j] = vx[j] + share * differenceInDistanceX
                    vy[j] = vy[j] + share * differenceInDistanceY
                    vz[j] = vz[j] + share * differenceInDistanceZ

def averageEnergy():
    totalEnergy = 0
    for i in range(numberOfParticles):
        speedSquared = vx[i]**2 + vy[i]**2 + vz[i]**2
        totalEnergy = totalEnergy + 0.5 * mass * speedSquared
    return totalEnergy/numberOfParticles

def temperature():
    return (2/3)*averageEnergy()/boltzmannConstant

binWidth = 25
numberOfBins = 24
nAverage = 100
binLeft = []
binCentre = []
for b in range(numberOfBins):
    binLeft.append(b*binWidth)
    binCentre.append(b*binWidth + binWidth/2)

def countSpeeds():
    counts = [0] * numberOfBins
    for i in range(numberOfParticles):
        speed = math.sqrt(vx[i]**2 + vy[i]**2 + vz[i]**2)
        positionOfBin = int(speed//binWidth)
        if positionOfBin < numberOfBins:
            counts[positionOfBin] = counts[positionOfBin] + 1
    return counts

history = []

def averageCounts():
    averages = []
    for b in range(numberOfBins):
        total = 0
        for i in range(len(history)):
            total = total + history[i][b]
        averages.append(total/len(history))
    return averages

temp = temperature()
theory = []
for b in range(numberOfBins):
    v = binCentre[b]
    part1 = (mass / (2*math.pi*boltzmannConstant*temp))**1.5
    part2 = 4*math.pi*v**2
    part3 = math.exp(-mass*v**2/(2*boltzmannConstant*temp))
    f = part1*part2*part3
    theory.append(numberOfParticles*binWidth*f)

plt.ion()
fig = plt.figure(figsize=(5,8))
ax = fig.add_subplot(2,1,1,projection="3d")
ax2 = fig.add_subplot(2,1,2)

ax.set_xlim(-half,half)
ax.set_ylim(-half,half)
ax.set_zlim(-half,half)

ax.set_xticks([])
ax.set_yticks([])
ax.set_zticks([])

ax.set_box_aspect((1,1,1))

dots = ax.scatter(x,y,z,s=65,c=colors, depthshade=False)
temperatureText = ax.text2D(0.65,0.92,"",transform=ax.transAxes)

bars = ax2.bar(binLeft, [0]*numberOfBins, width = 0.9 *binWidth, align = "edge", alpha = 0.8)
ax2.set_xlim(0, numberOfBins * binWidth)
ax2.set_ylim(0, numberOfParticles)
ax2.set_xlabel("Particle speed (m/s)")
ax2.set_ylabel("Number of particles")
ax2.plot(binCentre, theory, color = "orange")

for frame in range(nFrames):
    if not plt.fignum_exists(fig.number):
        break

    for step in range(stepsPerFrame):
        bounceOffWalls()
        handleCollisions()
        moveParticles()

    dots.remove()
    dots = ax.scatter(x,y,z,s=65,c=colors, depthshade=False)
    temperatureText.set_text(str(round(temperature(),2))+"K")

    history.append(countSpeeds())
    if len(history) > nAverage:
        history.pop(0)
    average = averageCounts()
    for b in range(numberOfBins):
        bars[b].set_height(average[b])

    ax2.set_ylim(0, 1.2*max(max(theory),max(average)) + 1)

    plt.pause(0.001)

plt.ioff()
plt.show()

print("Starting speed :", round(initialSpeed, 1), "m/s")
print("1/2mv^2 :", 0.5*mass*initialSpeed**2,"J")
print("3/2kt :",1.5*boltzmannConstant*initialTemperature,"J")
print("Distance moved in one time step:",timeStep*initialSpeed,"m")