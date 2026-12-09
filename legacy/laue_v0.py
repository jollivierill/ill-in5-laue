"""Version 0 of the Laue alignment tool, kept for reference: use ``laueorient``.

Documentation: https://jollivierill.github.io/ill-in5-libs-docs/
"""
from numpy import rad2deg, pi, where, vstack, log
import gemmi as gem
from matplotlib.pyplot import subplots
from matplotlib.widgets import Slider  #, Button
import matplotlib.patches as patches
from importlib import reload
import libs.eulerrotationslib as elib
reload(elib)
from libs.eulerrotationslib import (backwardlaue, read_image_from_OE, hkl_labels)

# --------------- class for plotting the laue Braggs ansd moving them ------------------

class LaueBraggs:
    def __init__(self):

        # detector dimensions (Orient Express detector size)
        xlim,ylim = self.detector_size
        self.min_x, self.max_x, self.min_y, self.max_y = -xlim/2., xlim/2., -ylim/2., ylim/2.

        self.run()


    def run(self):
        
        # Comoute detector positions, intensities (`gemmi`) and correspondng (h,k,l)
        det_spots, intensities, HKL, central_spot = backwardlaue(det_distance = self.detector_distance, 
                                                                 det_size  = self.detector_size,
                                                                 small_molecule = self.small, 
                                                                 xtal_axes = (self.U,self.W),
                                                                 rotation = self.rotation, 
                                                                 )
        
        self.x, self.y = det_spots
        self.intensities = intensities
        self.theta, self.phi, self.gamma = self.rotation

        # OrientExpress raw nxs file
        self.image = read_image_from_OE(self.data_file)
        
        # image dimension
        self.xlen,self.ylen = self.image.shape

        # Beam center
        self.xo,self.yo = central_spot['x'], central_spot['y']

        # detector image shape
        self.fig.set_size_inches((8,8*self.xlen/self.ylen))

        # # Make sliders
        axtheta = self.fig.add_axes([0.25, 0.075, 0.5, 0.03])
        thetaS = Slider(axtheta, label=r'$\Theta$ // $\vec{k}_i$', valmin=-rad2deg(pi/2.), valmax=rad2deg(pi/2.), valinit=self.theta,valstep=0.01)

        axphi = self.fig.add_axes([0.25, 0.05, 0.5, 0.03])
        phiS = Slider(axphi, label=r'$\Phi \perp  \vec{k}_i$', valmin=-rad2deg(pi/2.), valmax=rad2deg(pi/2.),valinit=self.phi, valstep=0.01)

        axgamma = self.fig.add_axes([0.25, 0.025, 0.5, 0.03])
        gammaS = Slider(axgamma, label=r'$\Gamma$ // $z$', valmin=-rad2deg(pi/2.), valmax=rad2deg(pi/2.), valinit=self.gamma,valstep=0.01)

        axd = self.fig.add_axes([0.25, 0., 0.5, 0.03])
        dS = Slider(axd, label='d', valmin=30, valmax=70,valinit=self.detector_distance, valstep=0.01)


        # Populate plot with OE image first
        self.ax.imshow(self.image, cmap='gray_r', extent =[self.min_x, self.max_x, self.min_y, self.max_y])

        # Plot the calculated spots
        # self.old_scatter = self.ax.scatter(self.x + self.xo, self.y + self.yo, s=log(intensities) * self.Kint, alpha=0.2, label='Calculated Laue Spots')
        self.old_scatter = self.ax.scatter(self.x + self.xo, self.y + self.yo, s=intensities * self.Kint, alpha=0.2, label='Calculated Laue Spots')
        

        Xl,Yl,hl,kl,ll = hkl_labels(self.x + self.xo, self.y + self.yo, intensities, HKL, 0., self.max_hkl)
        for xl,yl,h,k,l in list(zip(Xl,Yl,hl,kl,ll))[-30:]: self.ax.text(xl,yl,f"({h},{k},{l})", fontsize=6)

        self.ax.plot(self.xo, self.yo, marker='+', markersize=14, linewidth=0.25, color='brown', alpha=0.5, label='_cross')
        self.ax.text(central_spot['x'], central_spot['y'], f"{central_spot['sstr']}", color='brown', fontsize=6);

  


        def update(val):
            self.theta, self.phi, self.gamma, d = thetaS.val, phiS.val, gammaS.val, dS.val

            det_spots, intensities, HKL, central_spot = backwardlaue(det_distance = d, 
                                                                     det_size  = self.detector_size,
                                                                     small_molecule = self.small, 
                                                                     xtal_axes = (self.U,self.W),
                                                                     rotation = (self.theta, self.phi, self.gamma), 
                                                                     )

            x,y = det_spots
            _ = [x.remove() for x in self.ax.texts]

            Xl,Yl,hl,kl,ll = hkl_labels(x + self.xo, y + self.yo, intensities, HKL, 0., self.max_hkl)
            for xl,yl,h,k,l in list(zip(Xl,Yl,hl,kl,ll))[-30:]: self.ax.text(xl,yl,f"({h},{k},{l})", fontsize=6)
            
            self.ax.text(central_spot['x'], central_spot['y'], f"{central_spot['sstr']}", color='brown', fontsize=6);

            # update the cross in middle scattering (0,0) of calculated spots 
            cross = [x for x in self.ax.lines if '_cross' in x.get_label()]
            _= [x.set_data([self.xo],[self.yo]) for x in cross]

            xx = vstack((x + self.xo, y + self.yo))
            self.old_scatter.set_offsets (xx.T)
            # self.old_scatter.set_sizes(log(intensities) * self.Kint)
            self.old_scatter.set_sizes(intensities * self.Kint)

            self.fig.canvas.draw_idle()

        # Apply the changes    
        thetaS.on_changed(update)
        phiS.on_changed(update)
        gammaS.on_changed(update)
        dS.on_changed(update)



# --------------- claas for dragging the beam center ------------------

class DraggablePoint:
    """Class for the beam center adjustment"""
    def __init__(self):
        point = patches.Circle((self.xo, self.yo), self.detector_size[0]/35., fc='brown', alpha=0.25, zorder=10, picker=True)
        self.ax.add_patch(point)
        
        self.point = point
        self.press = None
        self.contains = False

        self.cidpress = point.figure.canvas.mpl_connect('button_press_event', self.button_press_event)
        self.cidrelease = point.figure.canvas.mpl_connect('button_release_event', self.button_release_event)
        self.cidmotion = point.figure.canvas.mpl_connect('motion_notify_event', self.motion_notify_event)

    def button_press_event(self, event):
        if event.inaxes != self.point.axes: return
        self.contains = self.point.contains(event)[0]
        if (not self.contains): return
        self.press = self.point.center, event.xdata, event.ydata

    def button_release_event(self, event):
        self.press = None
        if event.inaxes != self.point.axes: return
        if (not self.contains): return
        self.xo, self.yo = self.point.center
        self.press = None
        self.point.figure.canvas.draw()


    def motion_notify_event(self, event):
        if self.press is None: return
        if event.inaxes != self.point.axes: return
        if (not self.contains): return
        self.point.center = (event.xdata, event.ydata)
        self.point.figure.canvas.draw()

       




# ------------------ Class `Laue` inheriting from all above ------------------------------

class Laue(LaueBraggs, DraggablePoint):


    def __init__(self, 
                 cif_file=None,
                 data_file=None,
                 nb_hkl=20,
                 max_hkl=100, 
                 detector_distance=45.0,
                 detector_size=None,
                 crystal_axes= ([1,0,0],[0,0,1]),
                 rotation = (0.,0.,0.),
                 beam_center=(0.,0.),
                 n_keep=500,
                 Kint = 1.0):
        
        self.Kint = Kint
        self.fig,self.ax = subplots(layout='constrained', clip_on=True)
        self.ax.axis('off')
        self.ax.set_aspect('equal')
        
        self.detector_distance=detector_distance
        self.cif_file=cif_file
        self.data_file=data_file
        self.nb_hkl=nb_hkl
        self.max_hkl=max_hkl
        self.detector_size=detector_size
        self.crystal_axes=crystal_axes,
        self.beam_center=beam_center
        self.n_keep=n_keep
        self.xo, self.yo = beam_center
        self.rotation = rotation
        self.U, self.W = crystal_axes

        # Orient Express detector size (mm)
        self.detector_size = detector_size if detector_size is not None else (252.0,198.0)

       # cif file structure factor calculator
        if cif_file is not None:
            self.small = gem.read_small_structure(cif_file)
            self.small.change_occupancies_to_crystallographic()
        else:
            self.small = None

        LaueBraggs.__init__(self)
        DraggablePoint.__init__(self)
 
