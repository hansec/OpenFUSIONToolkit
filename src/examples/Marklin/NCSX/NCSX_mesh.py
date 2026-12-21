#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
'''Generate the single field period NCSX mesh used in the Marklin NCSX example

Requires the gmsh and netCDF4 Python modules. The plasma boundary is read from the REGCOIL definition
used by the ThinCurr REGCOIL example.

  NCSX_period.h5    Plasma volume for one field period, centered on the phi = 0 symmetry plane

Half of a field period is meshed with gmsh and the other half is generated using stellarator symmetry,
(R, phi, Z) -> (R, -phi, -Z). OFT requires revolved periodic domains to be periodic about the x-axis, so
the mesh coordinates are a cyclic permutation of the device coordinates: (x, y, z) = (Z, X, Y). In these
coordinates the symmetry is a reflection in z combined with a reflection in x.

The mesh is refined around the sharp corners of the plasma boundary, based on its poloidal curvature, and is
coarser elsewhere. Quadratic cells are used to follow the curved boundary.
'''
import os
import sys
import numpy as np
from scipy.interpolate import CubicSpline, make_interp_spline
import gmsh
oft_root_path = os.getenv('OFT_ROOTPATH')
if oft_root_path is not None:
    sys.path.append(os.path.join(oft_root_path,'python'))
from OpenFUSIONToolkit.ThinCurr.meshing import build_regcoil_grid
from OpenFUSIONToolkit.meshing import write_native_mesh

BOUNDARY_FILE = '../../ThinCurr/REGCOIL/regcoil_out.li383.nc'
MESH_FILE = 'NCSX_period.h5'
MAX_SIZE = 0.07  # Edge length away from corners [m]
MIN_SIZE = 0.008  # Smallest edge length at corners [m]
CORNER_ANGLE = 0.8  # Angle spanned by each edge around corners [rad]
GROWTH_RATE = 0.4  # Increase in edge length per unit distance from corners
NTHETA, NPHI = 256, 65  # Boundary sampling (per field period); odd NPHI places a point at the half period
STELL_SYM = np.r_[-1.0,1.0,-1.0]  # Stellarator symmetry in mesh coordinates


def clamped_knots(t):
    '''Split a clamped knot vector into the unique knots and multiplicities used by gmsh'''
    knots, mults = np.unique(t, return_counts=True)
    return knots.tolist(), mults.tolist()


def add_boundary_patch(points):
    '''Add the cubic B-spline surface that interpolates a grid of points [nphi,ntheta,3]'''
    spl_theta = make_interp_spline(np.linspace(0.0,1.0,points.shape[1]), points, k=3, axis=1)
    spl_phi = make_interp_spline(np.linspace(0.0,1.0,points.shape[0]), spl_theta.c.swapaxes(0,1), k=3, axis=0)
    knots_theta, mults_theta = clamped_knots(spl_theta.t)
    knots_phi, mults_phi = clamped_knots(spl_phi.t)
    poles = [gmsh.model.occ.addPoint(*point) for point in spl_phi.c.reshape((-1,3))]
    return gmsh.model.occ.addBSplineSurface(poles, points.shape[1], degreeU=3, degreeV=3, knotsU=knots_theta,
        knotsV=knots_phi, multiplicitiesU=mults_theta, multiplicitiesV=mults_phi)


def corner_sizes(points):
    '''Get the edge length required by the poloidal curvature at each point of a boundary grid [nphi,ntheta,3]'''
    theta = np.linspace(0.0,2.0*np.pi,points.shape[1])
    spline = CubicSpline(theta, points, axis=1, bc_type='periodic')
    d1, d2 = spline(theta,1), spline(theta,2)
    radius = np.linalg.norm(d1,axis=2)**3/np.maximum(np.linalg.norm(np.cross(d1,d2),axis=2),1.E-10)
    return np.clip(CORNER_ANGLE*radius, MIN_SIZE, MAX_SIZE)


def match_points(r_find, r_ref, tol=1.E-6):
    '''Get the index in `r_ref` of each point in `r_find`'''
    dist = np.linalg.norm(r_find[:,np.newaxis,:]-r_ref[np.newaxis,:,:], axis=2)
    if dist.min(axis=1).max() > tol:
        raise ValueError('Mesh is not symmetric on the symmetry planes')
    return dist.argmin(axis=1)


# Evaluate the boundary for half of a field period and convert to mesh coordinates
rgrid, nfp = build_regcoil_grid(BOUNDARY_FILE, 'plasma', NTHETA, NPHI)
rgrid = rgrid[:(NPHI+1)//2,:,[2,0,1]]
rgrid = np.concatenate((rgrid, rgrid[:,:1,:]), axis=1)
phi_max = np.pi/nfp

# Build the volume, with the boundary and end caps split in half along Z = 0 (theta = 0, pi) so that the
# two halves of each end cap are mirror images
gmsh.initialize()
gmsh.option.setNumber('General.Terminal', 0)
gmsh.model.add('NCSX')
occ = gmsh.model.occ
patches = [add_boundary_patch(rgrid[:,:NTHETA//2+1,:]), add_boundary_patch(rgrid[:,NTHETA//2:,:])]
occ.fragment([(2, patch) for patch in patches], [])
occ.remove(occ.getEntities(0))  # Remove the B-spline poles (points used by the surfaces are kept)
occ.synchronize()
patches = [tag for _, tag in gmsh.model.getEntities(2)]


def on_plane(tag, phi):
    '''Check if a curve lies on a plane of constant phi'''
    lower, upper = gmsh.model.getParametrizationBounds(1, tag)
    pts = np.array(gmsh.model.getValue(1, tag, np.linspace(lower[0],upper[0],5))).reshape((-1,3))
    return np.all(abs(np.cos(phi)*pts[:,2]-np.sin(phi)*pts[:,1]) < 1.E-6)


caps = []
for phi in (0.0, phi_max):
    arcs = [tag for _, tag in gmsh.model.getEntities(1) if on_plane(tag, phi)]
    ends = [tag for _, tag in gmsh.model.getBoundary([(1, arcs[0])])]
    midline = occ.addLine(*ends)
    caps.append([occ.addPlaneSurface([occ.addCurveLoop([arc, midline])]) for arc in arcs])
occ.addVolume([occ.addSurfaceLoop(patches + caps[0] + caps[1])])
occ.synchronize()

# Mesh with quadratic elements, using the same (mirrored) mesh on both halves of each end cap
mirror = np.diag([-1.0,1.0,1.0,1.0]).flatten()
for cap in caps:
    gmsh.model.mesh.setPeriodic(2, [cap[1]], [cap[0]], mirror)
boundary_size = corner_sizes(rgrid)
corner_points = rgrid[boundary_size < MAX_SIZE,:]
boundary_size = boundary_size[boundary_size < MAX_SIZE]


def mesh_size(dim, tag, x, y, z, size):
    '''Edge length at a point, growing linearly with distance from the corners'''
    dist = np.sqrt(((corner_points-[x,y,z])**2).sum(axis=1))
    return min(MAX_SIZE, (boundary_size + GROWTH_RATE*dist).min())


gmsh.model.mesh.setSizeCallback(mesh_size)
gmsh.option.setNumber('Mesh.MeshSizeExtendFromBoundary', 0)
gmsh.option.setNumber('Mesh.MeshSizeFromPoints', 0)
gmsh.option.setNumber('Mesh.OptimizeNetgen', 1)
gmsh.model.mesh.generate(3)
gmsh.model.mesh.setOrder(2)
node_tags, r_all, _ = gmsh.model.mesh.getNodes()
_, cell_nodes = gmsh.model.mesh.getElementsByType(11)
gmsh.finalize()

# Extract the linear mesh and the midpoint of each edge
r_all = r_all.reshape((-1,3))
cell_nodes = np.searchsorted(np.sort(node_tags), cell_nodes).reshape((-1,10))
r_all = r_all[np.argsort(node_tags),:]
vertices, lc = np.unique(cell_nodes[:,:4], return_inverse=True)
lc = lc.reshape((-1,4))
r = r_all[vertices,:]
edges = np.vstack([lc[:,edge] for edge in ([0,1],[1,2],[0,2],[0,3],[2,3],[1,3])])
_, unique_edges = np.unique(cell_nodes[:,4:].flatten(order='F'), return_index=True)
edges = edges[unique_edges,:]
r_edge = r_all[cell_nodes[:,4:].flatten(order='F')[unique_edges],:]


def plane_dist(points, phi):
    '''Distance from a plane of constant phi'''
    return abs(np.cos(phi)*points[:,2]-np.sin(phi)*points[:,1])


# Generate the second half, sharing points on the symmetry plane at phi = 0
npoints = r.shape[0]
mid_plane = np.flatnonzero(plane_dist(r, 0.0) < 1.E-6)
r[mid_plane,2] = 0.0
off_plane = np.setdiff1d(np.arange(npoints), mid_plane)
sym_index = np.zeros((npoints,), dtype=np.int32)
sym_index[mid_plane] = mid_plane[match_points(r[mid_plane,:]*STELL_SYM, r[mid_plane,:])]
sym_index[off_plane] = npoints + np.arange(off_plane.shape[0])
r_full = np.vstack((r, r[off_plane,:]*STELL_SYM))
lc_full = np.vstack((lc, sym_index[lc]))
copy_edges = np.logical_not(np.isin(edges, mid_plane).all(axis=1))
edges_full = np.vstack((edges, sym_index[edges[copy_edges,:]]))
r_edge_full = np.vstack((r_edge, r_edge[copy_edges,:]*STELL_SYM))

# Pair points on the two ends of the field period: a point on the copied end is the same location as the
# point with matching (R, Z) on the original end, which is the mirror image of the point it was copied from
end_plane = np.flatnonzero(plane_dist(r, phi_max) < 1.E-6)
end_mirror = end_plane[match_points(r[end_plane,:]*np.r_[-1.0,1.0,1.0], r[end_plane,:])]
periodic_pairs = np.column_stack((sym_index[end_plane], end_mirror))

print('Field periods = {0}'.format(nfp))
print('Points        = {0}'.format(r_full.shape[0]))
print('Cells         = {0}'.format(lc_full.shape[0]))
write_native_mesh(MESH_FILE, 'tet', r_full, lc_full, np.ones((lc_full.shape[0],)), ho_info=(r_edge_full, edges_full, None),
    periodic_info=periodic_pairs)
