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
        self.nodes = numpy.vectorize(Point)(self.X, self.Y, self.Z) 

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
        self.num_vertical = self.left_element.num_vertical + self.middle_element.num_vertical + self.right_element.num_vertical
        # Stitch the three pieces side-by-side, removing duplicate interface columns
        self.X = numpy.concatenate((self.left_element.X[:, :-1, :], self.middle_element.X[:, :-1, :], self.right_element.X), axis=1)
        self.Y = numpy.concatenate((self.left_element.Y[:, :-1, :], self.middle_element.Y[:, :-1, :], self.right_element.Y), axis=1)
        self.Z = numpy.zeros_like(self.X)
        self.num_vertical = self.X.shape[1]
        self.nodes = numpy.vectorize(Point)(self.X, self.Y, self.Z)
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
    def __init__(self, widths, radii, min_div, num_horizontal):
        self.set_elements(widths, radii, min_div, num_horizontal)

    def set_elements(self, widths, radii, min_div, num_horizontal):
        self.widths = widths
        self.radii = radii
        self.lengths = numpy.diff(self.radii)
        self.min_div = min_div # 3
        self.num_horizontal = num_horizontal

        # Split each element into divisions of elements for conformal interfaces 
        resolution = min(self.widths) / self.min_div
        sorted_widths, width_class = numpy.unique(numpy.round(self.widths, 9), return_inverse=True)
        mapping = [[(sorted_widths[0], 0.0, self.min_div)]]
        for idx in range(1, len(sorted_widths)):
            width = sorted_widths[idx]
            last_width = sorted_widths[idx - 1]
            overhang = (width - last_width) / 2
            mid_x = last_width / 2 + overhang / 2
            num_divs = max(self.min_div, int(numpy.ceil(overhang / resolution)))
            left_overhang = (overhang, -mid_x, num_divs)
            right_overhang = (overhang, mid_x, num_divs)
            mapping.append([left_overhang] + mapping[-1] + [right_overhang])
        self.radial_divisions = [
            [
                Element(width, self.lengths[idx], num_divs, self.num_horizontal, self.radii[idx], mid_x)
                for (width, mid_x, num_divs) in mapping[width_class[idx]]
            ]
            for idx in range(len(self.widths))
        ]
        
        # Nodes & Coordinates
        w = sorted_widths[width_class]          # rounded widths, so ties compare exactly
        X_rows = list()
        Y_rows = list()
        node_rows = list()
        # Removing duplicate rows at interfaces
        for idx, radial in enumerate(self.radial_divisions):
            X = RotorMesh.stitch([element.X for element in radial])
            Y = RotorMesh.stitch([element.Y for element in radial])
            N = RotorMesh.stitch([element.nodes for element in radial])
            # keep the wider element's row at each radial interface
            drop_top = idx < len(self.radial_divisions) - 1 and w[idx] <= w[idx + 1]
            drop_bottom = idx > 0 and w[idx - 1] > w[idx]
            rows = slice(1 if drop_bottom else 0, -1 if drop_top else None)
            X_rows.append(X[rows])
            Y_rows.append(Y[rows])
            node_rows.append(N[rows])
        max_vertical_divisions = max(X.shape[1] for X in X_rows)
        nodes = list()
        X_elements = list()
        Y_elements = list()
        valid_elements  = list()
        for X, Y, N in zip(X_rows, Y_rows, node_rows):
            padding = (max_vertical_divisions - X.shape[1]) // 2
            pad_width = ((0, 0), (padding, padding), (0, 0))
            nodes.append(numpy.pad(N, pad_width, mode="constant", constant_values=Point(0, 0, 0)))
            X_elements.append(numpy.pad(X, pad_width, mode="constant", constant_values=numpy.nan))
            Y_elements.append(numpy.pad(Y, pad_width, mode="constant", constant_values=numpy.nan))
            valid = numpy.zeros((X.shape[0], max_vertical_divisions), dtype=bool)
            valid[:, padding : padding + X.shape[1]] = True
            valid_elements.append(valid)
        self.nodes = numpy.concatenate(nodes, axis=0)[:, :, 0]
        self.X = numpy.concatenate(X_elements, axis=0)[:, :, 0]
        self.Y = numpy.concatenate(Y_elements, axis=0)[:, :, 0]
        self.valid = numpy.concatenate(valid_elements, axis=0)

        # Boundaries: a valid node with any invalid 8-neighbour
        padded = numpy.pad(self.valid, 1)
        rows, cols = self.valid.shape
        interior = self.valid.copy()
        for di in (-1, 0, 1):
            for dj in (-1, 0, 1):
                interior &= padded[1 + di : 1 + di + rows, 1 + dj : 1 + dj + cols]
        boundary = self.valid & ~interior
        self.boundaries = numpy.argwhere(boundary)
        self.internals = numpy.argwhere(interior)
        # Per-side subsets (cardinal neighbour missing); corners appear in two
        self.top = numpy.argwhere(boundary & ~padded[2:, 1:-1])
        self.bottom = numpy.argwhere(boundary & ~padded[:-2, 1:-1])
        self.right = numpy.argwhere(boundary & ~padded[1:-1, 2:])
        self.left = numpy.argwhere(boundary & ~padded[1:-1, :-2])

    @staticmethod
    def stitch(arrays):
        # drop the shared interface column between neighbouring sub-elements
        return numpy.concatenate([a[:, :-1] for a in arrays[:-1]] + [arrays[-1]], axis=1)

    def plot_mesh(self, highlight=False):
        marker_size = 8
        plt.scatter(self.X[self.valid], self.Y[self.valid], color="b", s=marker_size)
        sides = {"top": self.top, "bottom": self.bottom, "right": self.right, "left": self.left, "all": self.boundaries}
        if highlight in sides:
            idx = sides[highlight]
            plt.scatter(self.X[idx[:, 0], idx[:, 1]], self.Y[idx[:, 0], idx[:, 1]], color="r", s=marker_size)
        plt.gca().set_aspect("equal")
        plt.show()


class ThermalDisk2D:
    def __init__(self, mesh:RotorMesh, Tpack, Ppack, Tgas, h_gas, omega, cp, k, relax=1.9, tol=1e-6, max_iter=20000):
        self.mesh = mesh
        self.Tpack = Tpack
        self.Ppack = Ppack
        self.Tgas = Tgas
        self.h_gas = h_gas
        self.omega = omega
        self.cp = cp
        self.k = k # Constant thermal conductivity (consider revising later)
        self.initialize(self.Tpack)
        self.solve()

    def get_face_h(self, radius):
        hub_radius = self.mesh.radii[-1]
        rho_ref = self.Ppack / (hub_radius * self.Tpack)
        # Viscosity
        mu = 1.458e-6 * self.Tpack**1.5 / (self.Tpack + 110.4)
        # Conductivity
        air_k = -2.5714e-8 * self.Tpack**2 + 9.30e-5 * self.Tpack + 6.686e-4
        # Prandtl Number
        Pr = mu * self.cp / air_k
        # Rotational Reynolds number
        Re_theta = rho_ref * self.omega * radius**2 / mu
        # Nusselt number (Free Disk Assumption)
        if Re_theta < 2.5e5:
            # Laminar
            Nu = 0.35 * Re_theta**0.5 * Pr**(1.0/3.0)
        elif Re_theta >= 2.5e5:
            # Turbulent
            Nu = 0.0197 * Re_theta**0.8 * Pr**0.6
        # Convection coefficient (at each face along the radius)
        h = Nu * air_k / radius
        return h


    # Initialize Temperatures
    def initialize(self, T0):
        numpy.vectorize(lambda node: setattr(node, "T", T0))(self.mesh.nodes[self.mesh.valid])

    # Solve boundary nodes
    def solve_boundaries(self, relax=1.9):
        max_change = 0
        for i, j in self.mesh.boundaries:
            neighbors = self.get_neighbors(i, j)
            # Cardinal neighbours only
            has_T = neighbors["T"] is not None
            has_B = neighbors["B"] is not None
            has_R = neighbors["R"] is not None
            has_L = neighbors["L"] is not None
            node = self.mesh.nodes[i, j]
            # Choose the right temperature and convection coefficient
            if i == self.mesh.valid.shape[0] - 1:
                Tinf = self.Tgas
                h = self.h_gas
            else:
                Tinf = self.Tpack
                h = self.get_face_h(node.y_coord)
            # External Corners
            if not has_T and not has_R:
                nodeB = self.mesh.nodes[neighbors["B"]]
                nodeL = self.mesh.nodes[neighbors["L"]]
                Tnew = self.external_corner(node, None, None, nodeB, nodeL, Tinf, h)
            elif not has_T and not has_L:
                nodeB = self.mesh.nodes[neighbors["B"]]
                nodeR = self.mesh.nodes[neighbors["R"]]
                Tnew = self.external_corner(node, None, nodeR, nodeB, None, Tinf, h)
            elif not has_B and not has_R:
                nodeT = self.mesh.nodes[neighbors["T"]]
                nodeL = self.mesh.nodes[neighbors["L"]]
                Tnew = self.external_corner(node, nodeT, None, None, nodeL, Tinf, h)
            elif not has_B and not has_L:
                nodeT = self.mesh.nodes[neighbors["T"]]
                nodeR = self.mesh.nodes[neighbors["R"]]
                Tnew = self.external_corner(node, nodeT, nodeR, None, None, Tinf, h)
            ### Plane Surfaces 
            elif not has_T:
                nodeB = self.mesh.nodes[neighbors["B"]]
                nodeL = self.mesh.nodes[neighbors["L"]]
                nodeR = self.mesh.nodes[neighbors["R"]]
                Tnew = self.plane_surface(node, None, nodeR, nodeB, nodeL, Tinf, h)
            elif not has_B:
                nodeT = self.mesh.nodes[neighbors["T"]]
                nodeL = self.mesh.nodes[neighbors["L"]]
                nodeR = self.mesh.nodes[neighbors["R"]]
                Tnew = self.plane_surface(node, nodeT, nodeR, None, nodeL, Tinf, h)
            elif not has_R:
                nodeT = self.mesh.nodes[neighbors["T"]]
                nodeB = self.mesh.nodes[neighbors["B"]]
                nodeL = self.mesh.nodes[neighbors["L"]]
                Tnew = self.plane_surface(node, nodeT, None, nodeB, nodeL, Tinf, h)
            elif not has_L:
                nodeT = self.mesh.nodes[neighbors["T"]]
                nodeB = self.mesh.nodes[neighbors["B"]]
                nodeR = self.mesh.nodes[neighbors["R"]]
                Tnew = self.plane_surface(node, nodeT, nodeR, nodeB, None, Tinf, h)
            # Internal Corners 
            elif neighbors["TR"] is None:
                # top-right internal corner
                nodeT = self.mesh.nodes[neighbors["T"]]
                nodeR = self.mesh.nodes[neighbors["R"]]
                nodeB = self.mesh.nodes[neighbors["B"]]
                nodeL = self.mesh.nodes[neighbors["L"]]
                Tnew = self.internal_corner(node, nodeT, nodeR, nodeB, nodeL, Tinf, h, orientation="top right")
            elif neighbors["TL"] is None:
                nodeT = self.mesh.nodes[neighbors["T"]]
                nodeR = self.mesh.nodes[neighbors["R"]]
                nodeB = self.mesh.nodes[neighbors["B"]]
                nodeL = self.mesh.nodes[neighbors["L"]]
                Tnew = self.internal_corner(node, nodeT, nodeR, nodeB, nodeL, Tinf, h, orientation="top left")
            elif neighbors["BR"] is None:
                nodeT = self.mesh.nodes[neighbors["T"]]
                nodeR = self.mesh.nodes[neighbors["R"]]
                nodeB = self.mesh.nodes[neighbors["B"]]
                nodeL = self.mesh.nodes[neighbors["L"]]
                Tnew = self.internal_corner(node, nodeT, nodeR, nodeB, nodeL, Tinf, h, orientation="bottom right")
            elif neighbors["BL"] is None:
                nodeT = self.mesh.nodes[neighbors["T"]]
                nodeR = self.mesh.nodes[neighbors["R"]]
                nodeB = self.mesh.nodes[neighbors["B"]]
                nodeL = self.mesh.nodes[neighbors["L"]]
                Tnew = self.internal_corner(node, nodeT, nodeR, nodeB, nodeL, Tinf, h, orientation="bottom left")
            else:
                # Fallback – should not happen for a true boundary node
                print(f"Warning: unclassified boundary node at ({i},{j})")
                print("Neighbors:", neighbors)
                Tnew = node.T          # keep old value
            change = relax * (Tnew - node.T)
            node.T += change
            max_change = max(max_change, abs(change))
        return max_change

    # Solve internal nodes
    def solve_internals(self, relax=1.0):
        max_change = 0.0
        for i, j in self.mesh.internals:
            node = self.mesh.nodes[i, j]
            change = relax * (self.interior(i, j) - node.T)
            node.T += change
            max_change = max(max_change, abs(change))
        return max_change

    def get_neighbors(self, i, j):
        ### Return dict of valid N/E/S/W & diagonal neighbours (or None)
        rows, cols = self.mesh.nodes.shape
        neighbors = {"T": None, "R": None, "B": None, "L": None, "TR": None, "TL": None, "BR": None, "BL": None}
        if i+1 < rows and self.mesh.valid[i+1, j]:
            neighbors["T"] = (i+1, j)
        if j+1 < cols and self.mesh.valid[i, j+1]:
            neighbors["R"] = (i, j+1)
        if i-1 >= 0 and self.mesh.valid[i-1, j]:
            neighbors["B"] = (i-1, j)
        if j-1 >= 0 and self.mesh.valid[i, j-1]:
            neighbors["L"] = (i, j-1)
        if i+1 < rows and j+1 < cols and self.mesh.valid[i+1, j+1]:
            neighbors["TR"] = (i+1, j+1)
        if i+1 < rows and j-1 >= 0 and self.mesh.valid[i+1, j-1]:
            neighbors["TL"] = (i+1, j-1)
        if i-1 >= 0 and j+1 < cols and self.mesh.valid[i-1, j+1]:
            neighbors["BR"] = (i-1, j+1)
        if i-1 >= 0 and j-1 >= 0 and self.mesh.valid[i-1, j-1]:
            neighbors["BL"] = (i-1, j-1)
        return neighbors

    # Equation for Interior Nodes
    def interior(self, i,j):
        node = self.mesh.nodes[i,j]
        nodeT = self.mesh.nodes[i+1,j]
        nodeR = self.mesh.nodes[i,j+1]
        nodeB = self.mesh.nodes[i-1,j]
        nodeL = self.mesh.nodes[i,j-1]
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
                    (dxL/dyT*nodeT.T + dx/dyB*nodeB.T + dyB/dxR*nodeR.T + dy/dxL*nodeL.T + Tinf*(h*dyT/self.k + h*dxR/self.k)) /
                    (dxL/dyT + dx/dyB + dyB/dxR + dy/dxL + h*dyT/self.k + h*dxR/self.k)
                )
            case "top left":
                Tnew = (
                    (dxR/dyT*nodeT.T + dx/dyB*nodeB.T + dy/dxR*nodeR.T + dyB/dxL*nodeL.T + Tinf*(h*dyT/self.k + h*dxL/self.k)) /
                    (dxR/dyT + dx/dyB + dy/dxR + dyB/dxL + h*dyT/self.k + h*dxL/self.k)
                )
            case "bottom right":
                Tnew = (
                    (dx/dyT*nodeT.T + dxL/dyB*nodeB.T + dyT/dxR*nodeR.T + dy/dxL*nodeL.T + Tinf*(h*dyB/self.k + h*dxR/self.k)) /
                    (dx/dyT + dxL/dyB + dyT/dxR + dy/dxL + h*dyB/self.k + h*dxR/self.k)
                )
            case "bottom left":
                Tnew = (
                    (dx/dyT*nodeT.T + dxR/dyB*nodeB.T + dy/dxR*nodeR.T + dyT/dxL*nodeL.T + Tinf*(h*dyB/self.k + h*dxL/self.k)) /
                    (dx/dyT + dxR/dyB + dy/dxR + dyT/dxL + h*dyB/self.k + h*dxL/self.k)
                )
            case _:
                raise ValueError("Invalid orientation")
        return Tnew

    def plane_surface(self, node:Point, nodeT:Point, nodeR:Point, nodeB:Point, nodeL:Point, Tinf, h):
        if nodeR is None:
            # Right Surface
            dxL = node.x_coord - nodeL.x_coord
            dyT = nodeT.y_coord - node.y_coord
            dyB = node.y_coord - nodeB.y_coord
            dy = dyT + dyB
            Tnew = (
                (dxL/dyT*nodeT.T + dxL/dyB*nodeB.T + dy/dxL*nodeL.T + Tinf*h*dy/self.k) /
                (dxL/dyT + dxL/dyB + dy/dxL + h*dy/self.k)
            )
        elif nodeL is None:
            # Left Surface
            dxR = nodeR.x_coord - node.x_coord
            dyT = nodeT.y_coord - node.y_coord
            dyB = node.y_coord - nodeB.y_coord
            dy = dyT + dyB
            Tnew = (
                (dxR/dyT*nodeT.T + dxR/dyB*nodeB.T + dy/dxR*nodeR.T + Tinf*h*dy/self.k) /
                (dxR/dyT + dxR/dyB + dy/dxR + h*dy/self.k)
            )
        elif nodeT is None:
            # Top Surface
            dyB = node.y_coord - nodeB.y_coord
            dxL = node.x_coord - nodeL.x_coord
            dxR = nodeR.x_coord - node.x_coord
            dx = dxL + dxR
            Tnew = (
                (dyB/dxL*nodeL.T + dyB/dxR*nodeR.T + dx/dyB*nodeB.T + Tinf*h*dx/self.k) /
                (dyB/dxL + dyB/dxR + dx/dyB + h*dx/self.k)
            )
        elif nodeB is None:
            # Bottom Surface
            dyT = nodeT.y_coord - node.y_coord
            dxL = node.x_coord - nodeL.x_coord
            dxR = nodeR.x_coord - node.x_coord
            dx = dxL + dxR
            Tnew = (
                    (dyT/dxL*nodeL.T + dyT/dxR*nodeR.T + dx/dyT*nodeT.T + Tinf*h*dx/self.k) /
                    (dyT/dxL + dyT/dxR + dx/dyT + h*dx/self.k)
                )
        return Tnew

    def external_corner(self, node:Point, nodeT:Point, nodeR:Point, nodeB:Point, nodeL:Point, Tinf, h):
        if nodeT is None and nodeR is None:
            # top right"
            dx = node.x_coord - nodeL.x_coord
            dy = node.y_coord - nodeB.y_coord
            Tnew = (
                (dx/dy*nodeB.T + dy/dx*nodeL.T + Tinf*h/self.k*(dx+dy)) /
                (dx/dy + dy/dx + h/self.k*(dx+dy))
            )
        elif nodeT is None and nodeL is None:
            # top left
            dx = nodeR.x_coord - node.x_coord
            dy = node.y_coord - nodeB.y_coord
            Tnew = (
                (dx/dy*nodeB.T + dy/dx*nodeR.T + Tinf*h/self.k*(dx+dy)) /
                (dx/dy + dy/dx + h/self.k*(dx+dy))
                )
        elif nodeB is None and nodeR is None:
            # bottom right
            dx = node.x_coord - nodeL.x_coord
            dy = nodeT.y_coord - node.y_coord
            Tnew = (
                (dx/dy*nodeT.T + dy/dx*nodeL.T + Tinf*h/self.k*(dx+dy)) /
                (dx/dy + dy/dx + h/self.k*(dx+dy))
            )
        elif nodeB is None and nodeL is None:
            # bottom left
            dx = nodeR.x_coord - node.x_coord
            dy = nodeT.y_coord - node.y_coord
            Tnew = (
                (dx/dy*nodeT.T + dy/dx*nodeR.T + Tinf*h/self.k*(dx+dy)) /
                (dx/dy + dy/dx + h/self.k*(dx+dy))
                )
        return Tnew

    def solve(self, relax=1.9, tol=1e-6, max_iter=20000):
        for it in range(1, max_iter + 1):
            change = max(self.solve_boundaries(relax), self.solve_internals(relax))
            if change < tol:
                return it
        raise RuntimeError(f"Not converged after {max_iter} sweeps (last change {change:.2e} K)")

    def temperature_field(self):
        T = numpy.full(self.mesh.valid.shape, numpy.nan)
        for i, j in numpy.argwhere(self.mesh.valid):
            T[i, j] = self.mesh.nodes[i, j].T
        return T

    def plot_solution(self):
        T = self.temperature_field()
        plt.scatter(self.mesh.X[self.mesh.valid], self.mesh.Y[self.mesh.valid], c=T[self.mesh.valid])
        plt.gca().set_aspect("equal")
        plt.colorbar()
        plt.show()

    def radial_profile(self, mode="average"):
        # One temperature per radial row, from that row's valid nodes only
        T = self.temperature_field()
        X = self.mesh.X
        valid = self.mesh.valid
        y = numpy.nanmax(self.mesh.Y, axis=1)          # a row's valid nodes all share one y
        profile = numpy.empty(len(y))
        for idx in range(len(y)):
            x = X[idx, valid[idx]]
            temperature_row = T[idx, valid[idx]]
            if mode == "center":                        # temperature on the x = 0 centerline
                profile[idx] = numpy.interp(0.0, x, temperature_row)
            else:                                       # width-averaged (trapezoid in x)
                profile[idx] = numpy.sum(0.5 * (temperature_row[1:] + temperature_row[:-1]) * numpy.diff(x)) / (x[-1] - x[0])
        return y, profile

    def get_temperature_at_radius(self, radius:numpy.array, mode="average"):
        y, profile = self.radial_profile(mode)
        return numpy.interp(radius, y, profile)


### Example (FPT values) ###

# Inputs
radii = numpy.array([15.26169324, 23.06403337, 31.71304588, 40.36205839, 49.01107091, 57.66008342, 62.418721]) / 1e3
widths = numpy.array([14.04421223, 4.99349768, 4.36931047, 3.12093605, 3.12093605, 6.2418721]) / 1e3
num_vertical = 3 #numpy.array([9, 5, 5, 4, 4, 5])
num_horizontal = 8 #numpy.array([10, 8, 8, 8, 8, 6])
Ppack = 400
Tpack = 300
Tgas = 1027
h_gas = 1964
omega = 5027
cp = 1146
k = 11.4
relax=1.9
tol=1e-6
max_iter=20000

# Results
rotormesh = RotorMesh(widths, radii, num_vertical, num_horizontal)
disk = ThermalDisk2D(rotormesh, Tpack, Ppack, Tgas, h_gas, omega, cp, k, relax, tol, max_iter)
disk.plot_solution()
print(disk.get_temperature_at_radius(radii))
