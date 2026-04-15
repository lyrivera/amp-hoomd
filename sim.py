import itertools
import math
import random
import gsd.hoomd
import hoomd
import numpy as np
import rowan

def generate_points(n, min_dist, Lx, Ly, Lz):
    """
      Generate n random points with a minimum keepaway
      distance min_dist within the simulation box. This
      is a brute force approach that only works reasonably
      well for dilute systems.
    """
    points = []
    while len(points) < n:
        new_p = (random.uniform(-Lx/2, Lx/2), 
                 random.uniform(-Ly/2, Ly/2), 
                 random.uniform(-Lz/2, Lz/2))
        # Check distance against all existing points
        if all(math.dist(new_p, p) >= min_dist for p in points):
            points.append(new_p)
    return np.array(points)

# Define simulation parameters
sigma   = 1                   # particle diameter
lambda_ = 40                  # dipolar coupling constant
alpha   = 1e4                 # langevin parameter (not used)
Pe      = 40                  # Peclet number
kT      = 1                   # thermal energy scale
phi     = 5e-4                # volume fraction
N       = 1000                # Number of particles
epsilon = 50                  # WCA repulsion parameter
# lambda12 = 12*lambda_       # Account for variations in constant definitions
lambda12 = lambda_
dt       = 2.5e-5             # simulation time step
n_dt_steps = 5e5              # number of time steps
L       = sigma * (N*np.pi/6/phi) ** (1./3.) # simulation box length for given phi

# keep particles slightly away from box boundaries to avoid initial 
# configuration issues with the minimum image convention
buffer = 3*sigma
positions = generate_points(N, 3*sigma, L-buffer, L-buffer, L-buffer)

# create initial frame with GSD package
frame = gsd.hoomd.Frame()
frame.particles.N = N
frame.particles.position = positions[:]
frame.particles.orientation = rowan.random.rand(N) # random quaternions for each particle
frame.particles.typeid = [0] * N
frame.configuration.box = [L, L, L, 0, 0, 0]
frame.particles.types = ["A"]
# frame.particles.moment_inertia = [[1]*3] * N # need to include inertia moments 

# create initial configuration file
with gsd.hoomd.open(name="init.gsd", mode="w") as f:
    f.append(frame)

# build simulation object
cpu = hoomd.device.CPU()
simulation = hoomd.Simulation(device=cpu, seed=1234)
simulation.create_state_from_gsd(filename="init.gsd")

# no need to set integrate_rotational_dof True because we dont care
# about dipoe rotations + we will later add rotational diffusion
# via the propulsion force
integrator = hoomd.md.Integrator(dt = dt, integrate_rotational_dof = False)

# cell = hoomd.md.nlist.Cell(buffer=0.4)
cell = hoomd.md.nlist.Tree(buffer=0.4)

# use WCA becasue Rosensweig steric repulsion is not implemented in HOOMD
wca = hoomd.md.pair.LJ(nlist=cell)
wca.params[("A", "A")] = dict(epsilon=epsilon, sigma = sigma)
wca.r_cut[("A", "A")] = sigma*2**(1.0 / 6.0)
integrator.forces.append(wca)

# Add dipole-dipole interactions. The newly implemented flag
# ignore_rotations will freeze the dipole moments in place,
# effectively modeling an infinite field and decoupling it from
# the particle physical rotations.
dipole = hoomd.md.pair.aniso.Dipole(cell, default_r_cut=6)
dipole.params[("A", "A")] = dict(A=lambda12, kappa=0)
dipole.dipole_params["A"] = dict( mu = (0.0, 0.0, 1.0), ignore_rotations = True)
integrator.forces.append(dipole)

# add brownian integration method
brow = hoomd.md.methods.Brownian(filter=hoomd.filter.All(), kT=kT)
integrator.methods.append(brow)

# add active force and rotational diffusion updater. The latter
# will add random rotation to the particles while keeping the
# dipole orientation fixed.
active = hoomd.md.force.Active(filter=hoomd.filter.All())
active.active_force["A"] = (Pe, 0, 0)
active.active_torque["A"] = (0, 0, 0)
rotational_diffusion_updater = active.create_diffusion_updater(
    trigger=1,
    rotational_diffusion=1,
)
integrator.forces.append(active)
simulation.operations.updaters.append(rotational_diffusion_updater)

# explicit magnetic field no longer needed if ignore_rotations=True
# magnetic = hoomd.md.external.field.Magnetic()
# magnetic.params["A"] = dict(B=(0, 0, alpha), mu=(0.0, 0.0, 1.0))
# magnetic.mu["A"] = (0.0, 0.0, 1.0)
# magnetic.B["A"]  = (0.0, 0.0, 1.0)
# integrator.forces.append(magnetic)

simulation.operations.integrator = integrator

# write simulation data to out.gsd file
gsd = hoomd.write.GSD(
    trigger=hoomd.trigger.Periodic(1000),
    filename="out.gsd",
)
# need to add momentum if we want velocities and other momentum-related
# quantities to also be logged in the output.
gsd.dynamic = ["property", "momentum"]
simulation.operations.writers.append(gsd)

# run simulation 
simulation.run(n_dt_steps)
