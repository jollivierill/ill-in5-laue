"""
`eulerrotation` lib contains the main routine `backwardlaue` to compute the Laue pattern knowing a 
an initial axes orientation guess (U // ki and W vertical), a detector distance, a detector size (OrientEprss by default),
a 'small molecule" as given by `gemmi` to compute the Bragg spot positions and the intensities and a additional rotation.
If no cif file, the lattice paramters (a,b,c) are 2pi and neutron intensities are not computed.

Documentation: https://jollivierill.github.io/ill-in5-libs-docs/
"""
import sys
from numpy import (array,pi,finfo,float32,argsort,abs,sin,cos, matrix, log, \
                  outer, arange, arccos, meshgrid,tan,ones,cross, where, eye, \
                  flipud, squeeze, asarray)
from numpy.linalg import norm
from silx import io
import gemmi as gem
from scipy.spatial.transform import Rotation




def backwardlaue(det_distance=45.0, det_size=(252.0,198.0), small_molecule=None, xtal_axes=None, rotation=None, Nb_hkl=20):
    """
    backwardlaue

    Enty point for the Laue as standlone. Aim at putting things with a single call to avoid
    calls during dynamic rotaiton uner the `lauelib` (relted to `mantid` eventually)

    -  
    """
    # Generate all possible hkl triplets
    H,K,L = meshgrid(arange(-Nb_hkl, Nb_hkl+1), arange(-Nb_hkl, Nb_hkl+1), arange(-Nb_hkl, Nb_hkl+1))
    H,K,L = H.flatten(),K.flatten(),L.flatten()

    #  get rid of spurious hkls
    mask1 = (H == 0) & (K == 0) & (L == 0)
    mask2 = (H**2 + K**2 + L**2) > 100
    mask = ~mask1 & ~mask2
    H,K,L = H[mask],K[mask],L[mask]

    # allowed wavevectors in the crystal frame (CF)
    # reciprocal lattice vectors from `gemmi` small molecule
    if small_molecule is not None:
        b1,b2,b3 = [[2.0*pi*xx for xx in (x,y,z)] for x,y,z in small_molecule.cell.reciprocal().orth.mat.tolist()]
    else:
        b1,b2,b3 = [1,0,0],[0,1,0],[0,0,1]

    K_CF = normalize(outer(b1, H) + outer(b2, K) + outer(b3, L), axis=0) # 3 x N

    # Set up the rotation matrix (also to be called during the `update`)
    # The origin instrument are the trivial I
    u1, w1 = array([1, 0, 0]), array([0, 0, 1])

    if xtal_axes is None: u2,w2 = u1,w1 
    else: u2,w2 = xtal_axes 

    v1,v2 = cross(w1, u1), cross(w2, u2)
    UB1 = array([u1/norm(u1), v1/norm(v1), w1/norm(w1)])
    UB2 = array([u2/norm(u2), v2/norm(v2), w2/norm(w2)])

    # initial axes guess before dynamic rotations
    axes_guess_orientation = matrix( UB1.T @ UB2 )


    # Calculate spot initial intensities (without Prues term)
    if small_molecule is not None:
        Int = log( structure_factor(small_molecule, H, K, L) )
    else:
        Int = ones(len(H)) * 10.0


    # call the core of the lib (should be also in the `update`)
    return backwardlauecore(H,K,L, Int, K_CF, axes_guess_orientation, rotation, det_distance=det_distance, det_size=det_size)



# -------------------------------------------------

def backwardlauecore(H,K,L, Int, K_CF, axes_guess_orientation, rotation, det_distance=None, det_size=None):
    """
    backwardlauecore

    local function.
    All business that is to be processed at each `update` of the figure when used from `lauelib`
    in applications.

    `axes_guess_orientation` is the guess norientation matrix
    `rotation` is a triplet of angles (in degreee), theta around U // ki, phii around V , in-plane perp to U and
    gamm around W vertical.

    Output: 
        film_vector are the (x,y) of the Brag spots
        Int: itensities of the spots o the detector
        (H,K,L): indices in the detector
        central_spot: dict of the closest spot from the beam axis (reverse) with its ;owest indices.

    -
    """
    if rotation is not None: R = Rotation.from_euler('xyz', rotation, degrees=True).as_matrix()
    else: R = eye(3)

    # final rotation matrix with dynamic rotations
    crystal_rotation_matrix = R @ axes_guess_orientation

    #  allowed wavevectors in the laboratory frame (LF)
    crystal_rotation_matrix = array(crystal_rotation_matrix)
    K_LF = normalize(crystal_rotation_matrix @ K_CF, axis=0)

    # Angle of allowed between wavevectors and the beam axis ("source_vector" = [1,0,0] // Ki)
    source_vector = array([1, 0, 0])
    sigma = arccos(- source_vector @ K_LF)

    # Get rid of wavevectors outside of 45 degree cone, as the reflected vectors will not hit film
    mask = ~(sigma > (pi/4 - 0.01))
    H,K,L = H[mask],K[mask],L[mask]
    K_LF = K_LF[:, mask]
    sigma = sigma[mask]
    Int = Int[mask]

    # Calculate reflected wavevectors
    # This reflect reflect x across y because backward scattering (negative X)
    K_R = normalize(reflect_across(source_vector, K_LF), axis=0)

    # Calculate film, i.e., detector surface, coordinates from reflected wavevectors
    # Here in the Lab frame ki // X (1,0,0), the detector axes are thus (Y,Z) == [-2:]
    film_vector = normalize(K_R[-2:, :], axis=0) * det_distance * tan(2 * sigma)

    # Enforce detector/film boundaries
    xlim,ylim = det_size
    xlim,ylim = xlim/2.,ylim/2.
    mask = (abs(film_vector[0]) < xlim) & (abs(film_vector[1]) < ylim)

    film_vector =  film_vector[:, mask]
    H,K,L = H[mask],K[mask],L[mask]
    sigma= sigma[mask]
    Int = Int[mask]

    # Calculate spot intensities (add Preuss term)
    Int *= scattering_intensity(sigma)
    Int *= norm(Int)

    # Get the axial idx (// ki) for labelling 
    dd = (film_vector[0]**2 + film_vector[1]**2)
    idx, = where(dd == dd.min())
    if len(idx) >= 1: ix, = where(abs(H[idx]) ==  abs(H[idx]).min())
    idx = idx[ix][0]
    central_spot = dict(x = film_vector[0][idx], 
                        y = film_vector[1][idx],
                        sstr=f"({H[idx]},{K[idx]},{L[idx]})")

    # Remove small intensity spots
    n_keep = 2000
    idx = argsort(Int)
    Int = Int[idx][-n_keep:]
    film_vector = film_vector[:, idx][:, -n_keep:]
    H,K,L = H[idx][-n_keep:],K[idx][-n_keep:],L[idx][-n_keep:]

    return  film_vector, Int, (H,K,L), central_spot




def hkl_labels(x,y,I,hkl, intensity_threshold, hkl_threshold):
    """Plot the labs if intensity above the threshold"""
    h,k,l = hkl
    EPS= finfo(float32).eps

    # Define how close spot positions need to be to be considered the same
    epsilon = 0.25
    # Loop over spots adding their intensities if they are the same location
    XYHKL = []
    # No way to improve with 0 intensities ...
    for idx in range(len(x)):
        if I[idx] > 0: 
            for jdx in range(idx+1,len(x)):
                if I[jdx] > 0.0: 
                    if (x[idx] - x[jdx])**2 + (y[idx] - y[jdx])**2 < epsilon:
                        # Each plane contributes to the spot intensity
                        I[idx] += I[jdx]
                        # Zero plane intensity once it is combined with another
                        I[jdx] = 0
                        # Label the spot with the lowest index for that location
                        hkli2 = h[idx]**2 + k[idx]**2 + l[idx]**2
                        hklj2 = h[jdx]**2 + k[jdx]**2 + l[jdx]**2
                        if hklj2 < hkli2:  h[idx],k[idx],l[idx] = h[jdx],k[jdx],l[jdx]
                        # Spots with their hkl index if they have sufficiently  intensity or low index.
            if ( (I[idx] > intensity_threshold) and (h[idx]**2 + k[idx]**2 + l[idx]**2 < hkl_threshold) ):
                XYHKL.append([x[idx],y[idx],h[idx],k[idx],l[idx]])

    Xl,Yl,hl,kl,ll = array(XYHKL).T
  
    return Xl,Yl,hl.astype(int),kl.astype(int),ll.astype(int) 


def read_image_from_OE(fname):
    """Read the nxs file from OrientExpress """
    try:
        im = flipud(squeeze(asarray(io.get_data(fname + ":://entry0/data/CameraDetector_data"))).T)
    except:
         im = flipud(squeeze(asarray(io.get_data(fname + ":://entry0/instrument/detector/data1"))).T)
         
    return im

# normalize array along an axis
def normalize(v, axis=0):
    return v / norm(v, axis=axis).reshape(*v.shape[:axis], 1, *v.shape[axis+1:])

# reflect x across y
def reflect_across(x, y):
    return 2 * outer(x, (x @ y)) - y


# call gemmi structure factor calculator
def structure_factor(small_molecule, H, K, L):
    """
    Compute neutron structure factor with the `gemmi` lib.
    Need first to have a .cif file of the crystal for knowing structure and 
    atomes for evaluating cross sections
    """
    calc = gem.StructureFactorCalculatorN(small_molecule.cell)
    S = [calc.calculate_sf_from_small_structure(small_molecule, (h,k,l)) for h,k,l in zip(H, K, L)]
    return abs(array(S)).real

# Preuss scattering intensity
# this is form factor for XRay only or detector/geometry dependent? Used also with neutrons here
def scattering_intensity(sigma):
    theta = pi/2 - sigma
    return (1.0 - cos(2.0*theta)**2) * (1.0 - 1.0 / tan(theta)**2) * cos(2.0*sigma)**3 / sin(theta)**2

