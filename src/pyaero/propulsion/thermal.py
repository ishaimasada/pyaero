import numpy, copy
import matplotlib.pyplot as plt
from pyaero.aerodynamics.curves import Point


class Element:
    def __init__(self, width, length, num_vertical, num_horizontal, start_y, mid_x=0):
        self.set_nodes(width, length, num_vertical, num_horizontal, start_y, mid_x)
        self.split = False

    def set_nodes(self, width, length, num_vertical, num_horizontal, start_y, mid_x):
        self.width = width
        self.length = length
        self.start_y = start_y
        self.mid_x = mid_x
        self.num_vertical = num_vertical
        self.num_horizontal = num_horizontal
        x = numpy.linspace(self.mid_x - self.width/2, self.mid_x + self.width/2, self.num_vertical)
        y = numpy.linspace(self.start_y, self.start_y + self.length, self.num_horizontal)
        z = 0 # 2D for turbine rotors
        self.X, self.Y, self.Z = numpy.meshgrid(x, y, z)
        self.nodes = numpy.vectorize(Point)(self.X, self.Y, self.Z) 
        # Boundaries
        self.set_boundaries(self.nodes)

    def set_length(self, length):
        new_y = numpy.linspace(self.start_y, self.start_y + length, self.num_horizontal)
        self.Y[:] = new_y[:, None, None]
        self.length = length

    def set_boundaries(self, nodes):
        self.left = nodes[:, 0].flatten()
        self.right = nodes[:, -1].flatten()
        self.top = nodes[-1, :].flatten()
        self.bottom = nodes[0, :].flatten()
        self.boundaries = numpy.concatenate((self.top, self.right, self.bottom, self.left))

    def split_element(self, adjacent_element):
        if adjacent_element.width >= self.width:
            raise ValueError("Adjacent element must be thinner than the element being split.")
        overhang_width = (self.width - adjacent_element.width) / 2
        overhang_num_vertical = max(3, (self.num_vertical - adjacent_element.num_vertical) // 2)
        # Middle element
        self.middle_element = copy.deepcopy(adjacent_element)
        self.middle_element.Y -= self.middle_element.start_y - self.start_y
        self.middle_element.start_y = self.start_y
        self.middle_element.set_length(self.length)
        # Right overhang
        self.right_element = Element(
            width=overhang_width,
            length=self.length,
            num_vertical=overhang_num_vertical,
            num_horizontal=self.num_horizontal,
            start_y=self.start_y,
            mid_x=self.mid_x + self.width/2 - overhang_width/2
        )
        # Left overhang
        self.left_element = Element(
            width=overhang_width,
            length=self.length,
            num_vertical=overhang_num_vertical,
            num_horizontal=self.num_horizontal,
            start_y=self.start_y,
            mid_x=self.mid_x - self.width/2 + overhang_width/2
        )
        # Stitch the three pieces side-by-side
        self.X = numpy.concatenate((self.left_element.X, self.middle_element.X, self.right_element.X), axis=1)
        self.Y = numpy.concatenate((self.left_element.Y, self.middle_element.Y, self.right_element.Y), axis=1)
        self.Z = numpy.zeros_like(self.X)
        self.nodes = numpy.vectorize(Point)(self.X, self.Y, self.Z)
        # Rebuild boundaries from the new node array
        self.set_boundaries(self.nodes)
        self.split = True
        

    def plot_element(self, show=True, highlight=False):
        marker_size = 10
        plt.scatter(self.X, self.Y, color="b", s=marker_size)
        match highlight:
            case "top":
                # Highlight top nodes
                x,y = Element.get_xy(self.top)
                plt.scatter(x,y, color="r", s=marker_size)
            case "bottom":
                # Highlight bottom nodes
                x,y = Element.get_xy(self.bottom)
                plt.scatter(x,y, color="r", s=marker_size)
            case "right":
                # Highlight right nodes
                x,y = Element.get_xy(self.right)
                plt.scatter(x,y, color="r", s=marker_size)
            case "left":
                # Highlight left nodes
                x,y = Element.get_xy(self.left)
                plt.scatter(x,y, color="r", s=marker_size)
            case "all":
                # Highlight all boundaries
                x,y = Element.get_xy(self.boundaries)
                plt.scatter(x,y, color="r", s=marker_size)
        if show == True:
            plt.show()
    
    # Helper method for plotting points (node --> x/y coordinates)
    @staticmethod
    def get_xy(nodes:numpy.array):
        x = numpy.array([point.x_coord for point in nodes])
        y = numpy.array([point.y_coord for point in nodes])
        return x, y


class RotorMesh:
    def __init__(self, widths, radii, num_vertical, num_horizontal):
        self.set_elements(widths, radii, num_vertical, num_horizontal)

    def set_elements(self, widths, radii, num_vertical, num_horizontal):
        self.widths = widths
        self.radii = radii
        self.lengths = numpy.diff(self.radii)
        self.num_vertical = num_vertical
        self.num_horizontal = num_horizontal
        self.elements = numpy.array([
            Element(
                self.widths[idx],
                self.lengths[idx],
                self.num_vertical[idx],
                self.num_horizontal, #[idx],
                self.radii[idx]
            )
            for idx in range(len(self.radii) - 1)
        ])
        # Split the elements to create a conformal mesh
        width_indices = numpy.argsort(self.widths)
        for width_idx, element_idx in enumerate(width_indices[1:], start=1):
            if self.elements[width_indices[width_idx - 1]].width < self.elements[element_idx].width:
                self.elements[element_idx].split_element(self.elements[width_indices[width_idx - 1]])
        # All nodes (output mesh)
        # clearest
        self.nodes = list()
        for element in self.elements:
            self.nodes.extend(element.nodes.ravel())
        self.nodes = numpy.array(list(set(self.nodes)))
        # Boundaries
        self.top = self.elements[-1].top.flatten()
        self.bottom = self.elements[0].bottom.flatten()
        self.right = numpy.array([element.right for element in self.elements]).flatten()
        self.left = numpy.array([element.left for element in self.elements]).flatten()
        # Account for overhanging parts of the ring elements
        for idx, element in enumerate(self.elements):
            if element.split == True and idx != len(self.elements)-1:
                self.right = numpy.append(self.right, element.right_element.top)
                self.left = numpy.append(self.left, element.left_element.top)
            elif element.split == True and idx == len(self.elements)-1:
                self.right = numpy.append(self.right, element.right_element.bottom)
                self.left = numpy.append(self.left, element.left_element.bottom)
        self.boundaries = numpy.concatenate((self.top, self.right, self.bottom, self.left))


    def plot_mesh(self, highlight=False):
        marker_size = 10
        # All nodes
        for element in self.elements:
            element.plot_element(show=False)
            plt.scatter(element.X, element.Y, color="b", s=marker_size)
        # Boundaries
        match highlight:
            case "top":
                # Highlight top nodes
                x,y = Element.get_xy(self.top)
                plt.scatter(x,y, color="r", s=marker_size)
            case "bottom":
                # Highlight bottom nodes
                x,y = Element.get_xy(self.bottom)
                plt.scatter(x,y, color="r", s=marker_size)
            case "right":
                # Highlight right nodes
                x,y = Element.get_xy(self.right)
                plt.scatter(x,y, color="r", s=marker_size)
            case "left":
                # Highlight left nodes
                x,y = Element.get_xy(self.left)
                plt.scatter(x,y, color="r", s=marker_size)
            case "all":
                # Highlight all boundaries
                x,y = Element.get_xy(self.boundaries)
                plt.scatter(x,y, color="r", s=marker_size)
        plt.gca().set_aspect('equal')
        plt.show()


class ThermalDisk2D:
    def __init__(self, mesh:RotorMesh, Tpack, Ppack, omega, cp, k):
        self.mesh = mesh
        self.Tpack = Tpack
        self.Ppack = Ppack
        self.omega = omega
        self.cp = cp
        self.k = k # Constant thermal conductivity (consider revising later)

    def solve_thermal(self):
        hub_radius = self.mesh.radii[-1]
        rho_ref = Ppack / (hub_radius * Tpack)
        # Viscosity
        mu = 1.458e-6 * Tpack**1.5 / (Tpack + 110.4)
        # Conductivity
        air_k = -2.5714e-8 * Tpack**2 + 9.30e-5 * Tpack + 6.686e-4
        # Prandtl Number
        Pr = mu * self.cp / air_k
        # Rotational Reynolds number
        Re_theta = rho_ref * self.omega * self.mesh.radii**2 / mu
        # Nusselt number
        Nu = self.get_Nu(Re_theta, Pr)
        # Convection coefficient (at each face along the radius)
        h_faces = Nu * air_k / self.mesh.radii

    # Nusselt Number for a Free Disk
    def get_Nu(self, Re_theta, Pr):
        Nu = numpy.empty_like(Re_theta)
        # Laminar
        Nu[Re_theta < 2.5e5] = 0.35 * Re_theta[Re_theta < 2.5e5]**0.5 * Pr**(1.0/3.0)
        # Turbulent
        Nu[Re_theta >= 2.5e5] = 0.0197 * Re_theta[Re_theta >= 2.5e5]**0.8 * Pr**0.6
        return Nu

    # Equation for Interior Nodes
    def interior(self, node:Point, nodeT:Point, nodeR:Point, nodeB:Point, nodeL:Point):
        dxR = nodeR.x_coord - node.x_coord
        dxL = node.x_coord - nodeL.x_coord
        dyT = nodeT.y_coord - node.y_coord
        dyB = node.y_coord - nodeB.y_coord
        dx = dxL + dxR
        dy = dyT + dyB
        Tnew = (
            ((dx/dyT)*nodeT.T + (dx/dyB)*nodeB.T + (dy/dxR)*nodeR.T + (dy/dxL)*nodeL.T) / 
            ((dx/dyT) + (dx/dyB) + (dy/dxR) + (dy/dxL))
        )
        return Tnew

    ### Boundary Conditions ###
    def internal_corner(self, node:Point, nodeT:Point, nodeR:Point, nodeB:Point, nodeL:Point, Tinf, h, orientation:str):
        dxR = nodeR.x_coord - node.x_coord
        dxL = node.x_coord - nodeL.x_coord
        dyT = nodeT.y_coord - node.y_coord
        dyB = node.y_coord - nodeB.y_coord
        dx = dxL + dxR
        dy = dyT + dyB
        match orientation:
            case "top right":
                Tnew = (
                    (dx/dyT*nodeT.T + dx/dyB*nodeB.T + dy/dxR*nodeR.T + dy/dxL*nodeL.T + Tinf*(h*dyB/self.k + h*dxR/self.k)) /
                    (dx/dyT + dx/dyB + dy/dxR + dy/dxL + h*dyB/self.k + h*dxR/self.k)
                )
            case "top left":
                Tnew = (
                    (dx/dyT*nodeT.T + dx/dyB*nodeB.T + dy/dxR*nodeR.T + dy/dxL*nodeL.T + Tinf*(h*dyB/self.k + h*dxL/self.k)) /
                    (dx/dyT + dx/dyB + dy/dxR + dy/dxL + h*dyB/self.k + h*dxL/self.k)
                )
            case "bottom right":
                Tnew = (
                    (dx/dyT*nodeT.T + dx/dyB*nodeB.T + dy/dxR*nodeR.T + dy/dxL*nodeL.T + Tinf*(h*dyT/self.k + h*dxR/self.k)) /
                    (dx/dyT + dx/dyB + dy/dxR + dy/dxL + h*dyT/self.k + h*dxR/self.k)
                )
            case "bottom left":
                Tnew = (
                    (dx/dyT*nodeT.T + dx/dyB*nodeB.T + dy/dxR*nodeR.T + dy/dxL*nodeL.T + Tinf*(h*dyT/self.k + h*dxL/self.k)) /
                    (dx/dyT + dx/dyB + dy/dxR + dy/dxL + h*dyT/self.k + h*dxL/self.k)
                )
            case _:
                raise ValueError("Invalid orientation")
        return Tnew

    def plane_surface(self, node:Point, nodeT:Point, nodeR:Point, nodeB:Point, nodeL:Point, Tinf, h, orientation:str):
        dxR = nodeR.x_coord - node.x_coord
        dxL = node.x_coord - nodeL.x_coord
        dyT = nodeT.y_coord - node.y_coord
        dyB = node.y_coord - nodeB.y_coord
        dx = dxL + dxR
        dy = dyT + dyB
        match orientation:
            case "right":
                Tnew = (
                    (dxL/dyT*nodeT.T + dxL/dyB*nodeB.T + dy/dxL*nodeL.T + Tinf*h*dy/self.k) /
                    (dxL/dyT + dxL/dyB + dy/dxL + h*dy/self.k)
                )
            case "left":
                Tnew = (
                    (dxR/dyT*nodeT.T + dxR/dyB*nodeB.T + dy/dxR*nodeR.T + Tinf*h*dy/self.k) /
                    (dxR/dyT + dxR/dyB + dy/dxR + h*dy/self.k)
                )
            case "top":
                Tnew = (
                    (dyB/dxL*nodeL.T + dyB/dxR*nodeR.T + dx/dyB*nodeB.T + Tinf*h*dx/self.k) /
                    (dyB/dxL + dyB/dxR + dx/dyB + h*dx/self.k)
                )
            case "bottom":
                Tnew = (
                    (dyT/dxL*nodeL.T + dyT/dxR*nodeR.T + dx/dyT*nodeT.T + Tinf*h*dx/self.k) /
                    (dyT/dxL + dyT/dxR + dx/dyT + h*dx/self.k)
                )
            case _:
                raise ValueError("Invalid orientation")
        return Tnew

    def external_corner(self, node:Point, nodeT:Point, nodeR:Point, nodeB:Point, nodeL:Point, Tinf, h, orientation:str):
        dxR = nodeR.x_coord - node.x_coord
        dxL = node.x_coord - nodeL.x_coord
        dyT = nodeT.y_coord - node.y_coord
        dyB = node.y_coord - nodeB.y_coord
        match orientation:
            case "top right":
                dx = dxL
                dy = dyB
                Tnew = (
                    (dx/dy*nodeB.T + dy/dx*nodeL.T + Tinf*h/self.k*(dx+dy)) /
                    (dx/dy + dy/dx + h/self.k*(dx+dy))
                )
            case "top left":
                dx = dxR
                dy = dyB
                Tnew = (
                    (dx/dy*nodeB.T + dy/dx*nodeR.T + Tinf*h/self.k*(dx+dy)) /
                    (dx/dy + dy/dx + h/self.k*(dx+dy))
                )
            case "bottom right":
                dx = dxL
                dy = dyT
                Tnew = (
                    (dx/dy*nodeT.T + dy/dx*nodeL.T + Tinf*h/self.k*(dx+dy)) /
                    (dx/dy + dy/dx + h/self.k*(dx+dy))
                )
            case "bottom left":
                dx = dxR
                dy = dyT
                Tnew = (
                    (dx/dy*nodeT.T + dy/dx*nodeR.T + Tinf*h/self.k*(dx+dy)) /
                    (dx/dy + dy/dx + h/self.k*(dx+dy))
                )
            case _:
                raise ValueError("Invalid orientation")
        return Tnew


### Example (FPT values) ###

# Inputs
radii = numpy.array([15.26169324, 23.06403337, 31.71304588, 40.36205839, 49.01107091, 57.66008342, 62.418721]) / 1e3
widths = numpy.array([14.04421223, 4.99349768, 4.36931047, 3.12093605, 3.12093605, 6.2418721]) / 1e3
num_vertical = numpy.array([9, 5, 5, 4, 4, 5])
num_horizontal = 8 #numpy.array([10, 8, 8, 8, 8, 6])
Ppack = 400
Tpack = 300
omega = 5027
cp = 1146

# Results
rotormesh = RotorMesh(widths, radii, num_vertical, num_horizontal)
rotormesh.plot_mesh()
# solution = ThermalDisk2D(rotormesh, Ppack, Tpack, omega, cp)
