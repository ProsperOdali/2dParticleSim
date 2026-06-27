# This program runs simulations
# that plays around with the assumptions
# of the Kinetic theory of gases (but in 2d)
# and tries to do some statistics

import multiprocessing
import numpy as np
from typing import Iterable
import pandas as pd
from time import perf_counter

class Particle():
    def __init__(self,
                 id_num: int,
                 center: np.ndarray|None=None,
                 radius: np.ndarray|None=None,
                 mass: np.ndarray|None=None) -> None:
        """Initialize a Particle object with an ID number, center position, radius, and mass.
        If center, radius, or mass are not provided, they will be initialized as None.
        Args:
            id_num (int): The ID number of theparticle.
            center (np.ndarray | None, optional): The center position of the particle as a numpy array. Defaults to None.
            radius (np.ndarray | None, optional): The radius of the particle as a numpy array. Defaults to None.
            mass (np.ndarray | None, optional): The mass of the particle as a numpy array. Defaults to None.
        """
        self.id_num = id_num
        self.center = center
        self.radius = radius
        self.mass = mass
        self.velocity: np.ndarray = np.array([np.random.randn(), np.random.randn()])

    def collides_with(self, other) -> bool:
        """Method of the Particle class that checks if two particle objects just collided
        Args:
            self: Particle object
            other: Particle object
        """
        center_to_center = np.linalg.norm(self.center - other.center)
        if center_to_center <= self.radius + other.radius:
            return True
        else:
            return False
        
    def handle_collision(self, other) -> tuple:
       """Method of the Particle class that calculates the resulting velocities of Particle objects
       just after collisions.
       Args:
            self: Particle object
            other: Particle object
       """
       # Calculate the distance between the ceter of the objects
       center_to_center = np.linalg.norm(self.center - other.center)

       # Calculate the amount of overlap needed to unstick the particles
       overlap = self.radius + other.radius - center_to_center

       # Calculate the contact noraml
       contact_normal = (self.center - other.center) / (np.linalg.norm((self.center - other.center)) + 0.00001)

       # Unstick the particle
       self.center = self.center - contact_normal * (overlap / 2)
       other.center = other.center + contact_normal * (overlap / 2)

       # Calculate the normal and tangent velocity components of the particles after collision
       self_normal_velocity_component_before = np.dot(contact_normal, self.velocity)
       self_tangent_velocity_component = self.velocity - contact_normal * self_normal_velocity_component_before

       other_normal_velocity_component = np.dot(contact_normal, other.velocity)
       other_tangent_velocity_component = other.velocity - contact_normal * other_normal_velocity_component

       self_normal_velocity_component_after = ((self.mass - other.mass) * self_normal_velocity_component_before + 2 * other.mass * other_normal_velocity_component) / (self.mass + other.mass)
       other_normal_velocity_component_after = ((other.mass - self.mass) * other_normal_velocity_component + 2 * self.mass * self_normal_velocity_component_before) / (self.mass + other.mass)

       # Calculate the final velocities
       self_final = self_tangent_velocity_component + contact_normal * self_normal_velocity_component_after
       other_final = other_tangent_velocity_component + contact_normal * other_normal_velocity_component_after

       return (self_final, other_final)
    
    def update(self, vector: tuple, timestep: float) -> None:
      self.center = self.center + vector * timestep

# Define a function to create Particle objects
def make_particles(numberOfParticles: int,
               center: Iterable[tuple[float, float]]|None=None,
               radius: float|None=5,
               mass: float|None=50,
               frame_size: tuple[int, int]|None=(1000, 1000)) -> list:
    """A convenience function to make multiple Particle objects.
    The number of Particle objects to create must be entered. If center, radius and mass are not provided, they will be initialized as None.
    Args:
        numberOfParticles (int): The number of Particles objects to create.
        center (Iterable[tuple]): An iterable of tuples for the center of the Particle objects. Defaults to None.
        radius (float): The radius each Particle object must have. Defaults to None.
        mass (float): The mass of each Particle object. Defaults to None.
    """
    if center == None:
        centerList = [np.array([np.random.randint(100, frame_size[0] - 100), np.random.randint(100, frame_size[1] - 100)])\
                       for _ in range(numberOfParticles)]
    else:
        centerList = [pos for pos in center]

    return [Particle(i, centerList[i], radius, mass) for i in range(numberOfParticles)]

# Define a function that creates our grid
def make_grid(particleList: list[Particle],
              bounds:  tuple[int, int],
              grid_size: int|None) -> list[list]:
    numberOfCells = (bounds[0] // grid_size) * (bounds[1] // grid_size)
    grid = [[] for _ in range(numberOfCells)]
    for particles in particleList:
        xycoord = (int(particles.center[0]) // grid_size, int(particles.center[1]) // grid_size)
        grid[(bounds[0] // grid_size) * xycoord[0] + xycoord[1]].append(particles)
    return grid

def simulation(numberOfParticles: int,
         radius: float|None=5,
         mass: float|None=50,
         time: float|None=300,
         dt: float|None=0.1) -> None:
    data = [["time", "id", "x", "y", "vx", "vy", "energy"]]
    particles = make_particles(numberOfParticles, radius=radius, mass=mass)
    t = 0
    start1 = perf_counter()
    while t < time:
        for particle in particles:
            data.append([t, particle.id_num,
                         particle.center[0], particle.center[1],
                         particle.velocity[0], particle.velocity[1],
                         (1/2)*particle.mass*(np.linalg.norm(particle.velocity)**2)])

        for particle in particles:
                if (particle.center[0] - particle.radius <= 0) and (particle.velocity[0] < 0):
                    particle.velocity[0] = -particle.velocity[0]
                    particle.center += particle.velocity * dt
                if (particle.center[0] + particle.radius >= 1000) and (particle.velocity[0] > 0):
                    particle.velocity[0] = -particle.velocity[0]
                    particle.center += particle.velocity * dt    
                if (particle.center[1] - particle.radius <= 0) and (particle.velocity[1] < 0):
                    particle.velocity[1] = -particle.velocity[1]
                    particle.center +=particle.velocity * dt
                if (particle.center[1] +particle.radius >= 1000) and (particle.velocity[1] > 0):
                    particle.velocity[1] = -particle.velocity[1]
                    particle.center += particle.velocity * dt

        grid = make_grid(particles, bounds=(1000, 1000), grid_size=20)
        for cell in grid:
            for i in range(0, len(cell)):
                for j in range(i + 1, len(cell)):
                    if cell[i].collides_with(cell[j]):
                        cell[i].velocity, cell[j].velocity = cell[i].handle_collision(cell[j])

        for particle in particles:
            particle.update(particle.velocity, dt)                

        t += dt
        t = round(t, 2)

    end1 = perf_counter()

    start2 = perf_counter()
    pd.DataFrame(data).to_csv(f"Simulation with {numberOfParticles} number of particles, time = {time}, dt = {dt}.csv", header=False, index=False)
    end2 = perf_counter()

    print(f"Simulation ran for {end1 - start1} seconds")
    print()
    print(f"Creating the csv file took {end2 - start2} seconds")
    print("----------------------------------------------")


# Utilize parallelism
def main() -> None:
    simulations = []    
    numberOfParticles = [5000, 10000]
    for num in numberOfParticles:
        p = multiprocessing.Process(target=simulation, args=[num])
        p.start()
        simulations.append(p)

    for sim in simulations:
        sim.join()


if __name__ == "__main__":
    main()