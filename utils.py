from typing import Iterable
import numpy as np


import numpy as np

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
               mass: float|None=1,
               world_size: tuple[int, int]|None=(2500, 2500)) -> list:
    """A convenience function to make multiple Particle objects.
    The number of Particle objects to create must be entered. If center, radius and mass are not provided, they will be initialized as None.
    ----------------
    Parameters:
        numberOfParticles (int): The number of Particles objects to create.
        center (Iterable[tuple]): An iterable of tuples for the center of the Particle objects. Defaults to None.
        radius (float): The radius each Particle object must have. Defaults to None.
        mass (float): The mass of each Particle object. Defaults to None.
    """ 
    if center == None:
        centerList = [np.array([np.random.randint(5, world_size[0] - 5), np.random.randint(5, world_size[1] - 5)])\
                       for _ in range(numberOfParticles)]
    else:
        centerList = [pos for pos in center]

    return [Particle(i, centerList[i], radius, mass) for i in range(numberOfParticles)]