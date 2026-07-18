# This program runs simulations
# that plays around with the assumptions
# of the Kinetic theory of gases (but in 2d)
# and tries to do some statistics

import multiprocessing
import numpy as np
from typing import Iterable
import pandas as pd
from time import perf_counter
from utils import *
from collections import defaultdict

def simulation(numberOfParticles: int,
         radius: float|None=1,
         mass: float|None=50,
         time: float|None=200,
         dt: float|None=0.1, pack_factor=0.001) -> None:
    data = [["time", "id", "v"]]
    L = int(np.sqrt((numberOfParticles * np.pi)/pack_factor))
    particles = make_particles(numberOfParticles, radius=radius, mass=mass, world_size=(L, L))
    t = 0
    start1 = perf_counter()
    while t < time:
        for particle in particles:
            if int(t) % 20 == 0:
                data.append([t, particle.id_num, particle.velocity])

        for particle in particles:
            if (particle.center[0] - particle.radius <= 0) and (particle.velocity[0] < 0):
                particle.velocity[0] = -particle.velocity[0]
                particle.center += particle.velocity * dt
            if (particle.center[0] + particle.radius >= L) and (particle.velocity[0] > 0):
                particle.velocity[0] = -particle.velocity[0]
                particle.center += particle.velocity * dt    
            if (particle.center[1] - particle.radius <= 0) and (particle.velocity[1] < 0):
                particle.velocity[1] = -particle.velocity[1]
                particle.center +=particle.velocity * dt
            if (particle.center[1] +particle.radius >= L) and (particle.velocity[1] > 0):
                particle.velocity[1] = -particle.velocity[1]
                particle.center += particle.velocity * dt

        m = int(L/2)
        cell_x, cell_y = (L/m, L/m)
        grid = defaultdict(list)
        for particle in particles:
            grid[(int(particle.center[0]) // cell_x, int(particle.center[1]) // cell_y)].append(particle)


        for cell, particles_in_cell in grid.items():
            for i in range(0, len(particles_in_cell)):
                for j in range(i + 1, len(particles_in_cell)):
                    if particles_in_cell[i].collides_with(particles_in_cell[j]):
                        particles_in_cell[i].velocity, particles_in_cell[j].velocity = particles_in_cell[i].handle_collision(particles_in_cell[j])

            if cell[1] == L // cell_y - 1:
                neighbors = [(cell[0]+1, cell[1]), (cell[0]+1, cell[1]-1), (cell[0], cell[1]-1)]
                for p in particles_in_cell:
                    for neighbor in neighbors:
                        if grid.get(neighbor) is None:
                            continue
                        else:
                            for q in grid.get(neighbor):
                                if p.collides_with(q):
                                    p.velocity, q.velocity = p.handle_collision(q)
            else:
                neighbors = [(cell[0]+1, cell[1]+1), (cell[0]+1, cell[1]), (cell[0]+1, cell[1]-1), (cell[0], cell[1]-1)]
                for p in particles_in_cell:
                    for neighbor in neighbors:
                        if grid.get(neighbor) is None:
                            continue
                        else:
                            for q in grid.get(neighbor):
                                if p.collides_with(q):
                                    p.velocity, q.velocity = p.handle_collision(q)

        for particle in particles:
            particle.update(particle.velocity, dt)                

        t += dt
        t = round(t, 2)

    end1 = perf_counter()

    #start2 = perf_counter()
    #pd.DataFrame(data).to_csv(f"Simulation with {numberOfParticles} number of particles, time = {time}, dt = {dt}.csv", header=False, index=False)
    #end2 = perf_counter()

    print(f"Simulation for {numberOfParticles} particles ran for {(end1 - start1):.5f} seconds")
    print()
    print(f"Dimension: L x L, cell size:{cell_x} x {cell_y}, particle radius={radius}, pack_factor={pack_factor}, world size: {L} x {L}")
    #print(f"Creating the csv file took {(end2 - start2):.5f} seconds")
    #print(f"Total runtime: {(((end1 - start1) ) / 60):.5f} minutes")
    print("-------------------------------------------------------------------------------------------------------")


# Utilize parallelism
def main() -> None:
    simulations = []    
    numberOfParticles = [100, 500, 1000, 5000, 10000, 100000]
    for num in numberOfParticles:
        p = multiprocessing.Process(target=simulation, args=[num])
        p.start()
        simulations.append(p)

    for sim in simulations:
        sim.join()


if __name__ == "__main__":
    main()