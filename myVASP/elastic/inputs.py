import os, sys
import numpy as np
import copy
import warnings
import itertools
from numpy import pi

from pymatgen.core.sites import PeriodicSite, Site
from pymatgen.core.composition import Composition
from pymatgen.core.structure import Structure, Molecule
from pymatgen.core.lattice import Lattice
from pymatgen.core.periodic_table import Element, get_el_sp
from pymatgen.io.vasp.inputs import Poscar
from pymatgen.util.typing import CompositionLike, SpeciesLike

from pymatgen.symmetry.analyzer import (
    PointGroupAnalyzer,
    SpacegroupAnalyzer,
)

from pymatgen.io.lammps.data import LammpsBox, lattice_2_lmpbox, LammpsData

from myVASP.myglobal import config_vars
from myVASP.myglobal import normalize_fract_coords, coords2fracts, fracts2coords
from myVASP.myglobal import coords_pbc, distance_pbc, to_half_matrix, generate_rotation_matrix


Input_Path =  config_vars["Input_Path"]
POTCAR_Path = config_vars["POTCAR_Path"]
Work_Path = config_vars["Work_Path"]

class myPOSCAR:
    def __init__(self, struct, sort=True):
        self.struct = struct
        self.sort = sort
        if self.sort:
            self.struct = self.struct.get_sorted_structure()
        self.get_struct_basic_info()

    def get_struct_basic_info(self):
        self.site_symbols = [site.specie.symbol for site in self.struct]
        self.symbols = [a[0] for a in itertools.groupby(self.site_symbols)]
        self.nsite_symbols = [len(tuple(a[1])) for a in itertools.groupby(self.site_symbols)]
        self.natoms = len(self.struct.sites)
        self.neles  = len(self.symbols)
        full_formula = ""
        for i in range(self.neles):
            full_formula +=self.symbols[i] + str(self.nsite_symbols[i])
        self.full_formula = full_formula
        self.reduced_formula = self.struct.composition.reduced_formula

    @classmethod
    def from_file(cls, fname, sort=True):
        struct = Structure.from_file(fname)
        return cls(struct, sort=sort)

    @classmethod
    def from_lmpdata(cls, fname, atom_style="full", sort_id=False, sort=True):
        thislmp = LammpsData.from_file(fname, atom_style=atom_style, sort_id=sort_id)
        return cls(thislmp.structure, sort=sort)

    def deepcopy(self):
        tmppos = copy.deepcopy(self)
        return tmppos

    def to_file(self, fname="POSCAR", direct=True, significant_figures=8):
        '''
        :param fname: filename
        :param direct: fractional or Catesian coordinates
        :param significant_figures: number of fractionnal digits
        :return: None
        '''
        p = Poscar(self.struct)
        p.write_file(fname, direct=direct, significant_figures=significant_figures)

    def to_lmpdata(self, fname, atom_style="atomic", is_sort=False, distance=6, velocity=8, charge=4):
        thislmp = LammpsData.from_structure(self.struct, atom_style=atom_style, is_sort=is_sort)
        thislmp.write_file(fname, distance=distance, velocity=velocity, charge=charge)

    def find_space_group(self):
        a = SpacegroupAnalyzer(self.struct)
        adata = a.get_symmetry_dataset()
        slabel = a.get_space_group_symbol()
        snum = a.get_space_group_number()
        plabel = a.get_point_group_symbol()
        pops = a.get_point_group_operations()
        wycks = adata["wyckoffs"]
        print(f" ss:{slabel} sn:{snum} ps:{plabel}")
        print("---")
        return pops, wycks

    def find_primitive(self):
        '''
        :return: primitive myPOSCAR
        '''
        primstr = self.struct.get_primitive_structure()
        outpos = myPOSCAR(primstr, sort=False)
        return outpos

    def add_site_property(self, site_prop, vals):
        ###site_prop = 'selective_dynamics'
        self.struct.add_site_property(site_prop, vals)

    def make_supercell(self, supercell):
        self.struct.make_supercell(supercell)
        b = to_half_matrix(self.struct.lattice.matrix)
        self.struct.lattice = Lattice(b)
        self.get_struct_basic_info()

    def delete_sites_by_inds(self, inds):
        if isinstance(inds, int):
            inds = [inds]
        elif isinstance(inds, np.ndarray):
            inds = list(inds)
        else:
            raise ValueError(f"The input {inds} is not valid!")
        inds = list(set(inds))
        for i in sorted(inds, reverse=True):
            self.struct.__delitem__(inds[i])
        self.get_struct_basic_info()

    ### for insert, append, replace, sort, replace_species, please read corresponding functions in pymatgen Structure
    def insert(self, i, species, coords,
               coords_are_cartesian=False, validate_proximity=False, properties=None, DISTANCE_TOLERANCE=0.5):
        if not coords_are_cartesian:
            new_site = PeriodicSite(species, coords, self.struct._lattice, properties=properties)
        else:
            frac_coords = self.struct._lattice.get_fractional_coords(coords)
            new_site = PeriodicSite(species, frac_coords, self.struct._lattice, properties=properties)

        if validate_proximity:
            for site in self.struct:
                if site.distance(new_site) < DISTANCE_TOLERANCE:
                    print(f"New site:{new_site} site:{site.coords} distance: {site.distance(new_site)}")
                    raise ValueError("New site is too close to an existing " "site!")
        self.struct._sites.insert(i, new_site)
        self.get_struct_basic_info()

    def append(self, species, coords, coords_are_cartesian=False, validate_proximity=False, properties=None):
        self.insert(self.natoms, species, coords,
                           coords_are_cartesian=coords_are_cartesian,
                           validate_proximity=validate_proximity, properties=properties)

    def replace(self, i, species, coords=None, coords_are_cartesian=False, properties=None):

        if coords is None:
            frac_coords = self.struct.sites[i].frac_coords
        elif coords_are_cartesian:
            frac_coords = self.struct._lattice.get_fractional_coords(coords)
        else:
            frac_coords = coords  # type: ignore

        new_site = PeriodicSite(species, frac_coords, self.struct._lattice, properties=properties)
        self.struct._sites[i] = new_site
        self.get_struct_basic_info()

    def offset(self, i, ioffset):
        '''
        :param i: int
        :param ioffset: 1 or -1
        '''
        el = self.struct.sites[i].species
        thisZ = el.Z
        thisZ += ioffset
        newel = Element.from_Z(thisZ)
        self.replace(i, newel.symbol)

    def sort(self, key=None, reverse=False):
        self.struct._sites.sort(key=key, reverse=reverse)
        self.get_struct_basic_info()


    def replace_species(self, species_mapping):
        sp_mapping = {get_el_sp(k): v for k, v in species_mapping.items()}
        sp_to_replace = set(sp_mapping.keys())
        sp_in_structure = set(self.struct.composition.keys())
        if not sp_in_structure.issuperset(sp_to_replace):
            warnings.warn(
                "Some species to be substituted are not present in "
                "structure. Pls check your input. Species to be "
                "substituted = %s; Species in structure = %s" % (sp_to_replace, sp_in_structure)
            )

        for site in self.struct.sites:
            if sp_to_replace.intersection(site.species):
                c = Composition()
                for sp, amt in site.species.items():
                    new_sp = sp_mapping.get(sp, sp)
                    try:
                        c += Composition(new_sp) * amt
                    except Exception:
                        c += {new_sp: amt}
                site.species = c
        self.get_struct_basic_info()


    def swap_axes(self, newaxes):
        orgstr = copy.deepcopy(self.struct)
        newmatrix = np.zeros([3,3])
        for i in range(3):
            for j in range(3):
                newmatrix[i][j] = orgstr.lattice.matrix[newaxes[i]][newaxes[j]]
        newlatt = Lattice(newmatrix)
        for i in range(len(self.struct.sites)):
            for j in range(3):
                self.struct.sites[i].coords[j] = orgstr.sites[i].coords[newaxes[j]]
            fcoords = coords2fracts(self.struct.sites[i].coords, newlatt)
            self.struct.sites[i].frac_coords = normalize_fract_coords(fcoords, style=1)
        self.struct.lattice = newlatt

    def change_site_species(self, symbols, iatoms, inds=None, randomize=False):
        if inds is None:
            inds = np.arange(len(self.struct.sites), dtype=int)
            if randomize:
                np.random.shuffle(inds)
        iatoms = np.array(iatoms)
        cumiatoms = np.cumsum(iatoms)
        for i in range(len(self.struct.sites)):
            iele = 0
            k = inds[i]
            for j in range(len(cumiatoms)):
                if k < cumiatoms[j]:
                    iele = j
                    break
            self.struct.sites[i].species = Element(symbols[iele])
        self.get_struct_basic_info()

    def modify_lattice(self, newmatrix, style=1):
        #style = 0: keep fractional coords
        #style = 1: keep cartesian coords
        #style = 2: remove fraction >= 1.0 or fraction < 0
        if style == 0:
             self.struct.lattice = Lattice(newmatrix)
             for i in range(len(self.struct.sites)):
                 fcoords = self.struct.sites[i].frac_coords
                 fcoords = normalize_fract_coords(fcoords, style=1)
                 self.struct.sites[i].coords = fracts2coords(fcoords, self.struct.lattice)
        elif style == 1:
            oldlatt = copy.deepcopy(self.struct.lattice)
            self.struct.lattice = Lattice(newmatrix)
            for i in range(len(self.struct.sites)):
                fcoords = self.struct.sites[i].frac_coords
                self.struct.sites[i].coords = fracts2coords(fcoords, oldlatt)
        elif style == 2:
            newlatt = Lattice(newmatrix)
            todel = []
            for i in range(len(self.struct.sites)):
                fcoords = self.struct.sites[i].frac_coords
                fcoords = normalize_fract_coords(fcoords, style=1)
                coords = fracts2coords(fcoords, self.struct.lattice)
                #coords = self.struct.sites[i].coords
                fcoords = coords2fracts(coords, newlatt)
                isvalid = True
                for k in range(3):
                    f = fcoords[k]
                    if f >= 1.0:
                        isvalid = False
                        break
                if not isvalid:
                    todel.append(i)
                self.struct.sites[i].frac_coords = fcoords

            self.struct.lattice = newlatt
            self.delete_sites_by_inds(todel)

    def distortion_struct(self, distort, distorttype):
        thisbox = copy.deepcopy(self.struct.lattice.matrix)
        if distorttype == "EOS":
            thisbox = (1.0+distort)*thisbox
        elif distorttype == "OD":
            thisbox[0][0] *= 1.0+distort
            thisbox[1][1] *= 1.0-distort
            thisbox[2][2] *= 1.0/(1.0-distort*distort)
        elif distorttype == "MD":
            thisbox[0][1] = distort
            thisbox[1][0] = distort
            thisbox[2][2] *= 1.0/(1.0-distort*distort)
        self.struct.lattice = Lattice(thisbox)
        for i in range(len(self.struct.sites)):
            fcoords = self.struct.sites[i].frac_coords
            self.struct.sites[i].coords = fracts2coords(fcoords, self.struct.lattice)

    def scale_struct(self, app_scale, style=1):
        '''
        :param app_scale:
        :param style: {1: scale_catesian and keep box unchanged, else: scale both
        :return:
        '''
        orgbox = copy.deepcopy(self.struct.lattice.matrix)
        s0 = 1.0
        s0 *= app_scale
        thislatt = Lattice(s0 * orgbox)
        if style==1:
            for i in range(len(self.struct.sites)):
                newcs = fracts2coords(self.struct.sites[i].frac_coords, thislatt)
                newfcs = coords2fracts(newcs, self.struct.lattice)
                self.struct.sites[i].frac_coords = newfcs
                self.struct.sites[i].coords = fracts2coords(newfcs, self.struct.lattice)
        else:
            self.struct.lattice = thislatt
            for i in range(len(self.struct.sites)):
                fcoords = self.struct.sites[i].frac_coords
                self.struct.sites[i].coords = fracts2coords(fcoords, self.struct.lattice)

    def find_thermal_expansion(self, temp):
        fatoms = np.array(self.nsite_symbols)/float(self.natoms)
        texp = 0.0
        for i in range(len(self.symbols)):
            el = Element(self.symbols[i])
            f = fatoms[i]
            try:
                e = el.__getattr__("coefficient_of_linear_thermal_expansion")
            except:
                e = 0.0
            texp += e*temp*f
        return texp

    def zero_coords(self, thres=[0.1, 0.1, 0.1], style=1):
        '''
        :param thres: tolerance in Cartesian
        :param style: style = {0: [-0.5, 0.5), 1: [0, 1.0)}. If style=2 and frac_coords>1-fthres, it assigns to -fthres
        :return: None
        '''
        thres = np.array(thres)
        fthres = coords2fracts(thres, self.struct.lattice)
        norm_style = style
        if norm_style > 1: norm_style = 1
        for i, site in enumerate(self.struct.sites):
            thisf = site.frac_coords
            thisf = normalize_fract_coords(thisf, style=norm_style)
            if style > 1:
                for k in range(len(thisf)):
                    f = thisf[k]
                    if f >= 1.0-fthres[k]:
                        thisf[k] = f - 1.0
            thiscs = fracts2coords(thisf, self.struct.lattice)
            self.struct.sites[i].coords = thiscs


    def find_center(self, zero_coords=True, thres=[0.1, 0.1, 0.1]):
        if zero_coords:
            self.zero_coords(thres=thres, style=2)
        fcent = np.zeros(3, dtype=float)
        cent = np.zeros(3, dtype=float)
        for i, site in enumerate(self.struct.sites):
            thisf = site.frac_coords
            fcent += thisf
        fcent /= self.natoms
        fcent = np.array(fcent)
        cent = fracts2coords(fcent, self.struct.lattice)
        return fcent, cent


    def add_vacuum(self, lvac=20.0, direction=2, center_coords=True, zero_coords=True, thres=[0.1, 0.1, 0.1]):
        if zero_coords:
            self.zero_coords(thres=thres, style=2)
        newmatrix = copy.deepcopy(self.struct.lattice.matrix)
        scale = (self.struct.lattice.lengths[direction] + lvac)/self.struct.lattice.lengths[direction]
        newmatrix[direction,:] *= scale
        newlatt = Lattice(newmatrix)
        shift = np.zeros(3)
        if center_coords:
            shift[direction] += lvac/2.0
        for i in range(len(self.struct.sites)):
            self.struct.sites[i].coords += shift
            fcoords = coords2fracts(self.struct.sites[i].coords, newlatt)
            self.struct.sites[i].frac_coords = normalize_fract_coords(fcoords, style=1)
        self.struct.lattice = Lattice(newmatrix)


    def select_by_radius(self, radius, depress=1):
        fcent, cent = self.find_center(zero_coords=True, thres=[0.1, 0.1, 0.1])
        todel = []
        for i, site in enumerate(self.struct.sites):
            cs = site.coords - cent
            if isinstance(depress, int):
                cs[depress] = 0.0
            d = np.linalg.norm(cs)
            if d > radius:
                todel.append(i)
        self.delete_sites_by_inds(todel)

    def select_by(self, vmin, vmax, by="coords", style="INCLUDE", delete=True):
        #print(f"vmin: {vmin} vmax:{vmax}")
        todel = []
        for i, site in enumerate(self.struct.sites):
            if by == "coords":
                thisv = site.coords
            elif by == "frac_coords":
                thisv = site.frac_coords
            elif by == "species":
                thisv = site.species.symbol

            if isinstance(thisv, list) or isinstance(thisv, np.ndarray):
                pass
            else:
                thisv = [thisv]
                vmin = [vmin]
                vmax = [vmax]

            isvalid = True
            for k in range(len(thisv)):
                if thisv[k] >= vmin[k] and thisv[k] < vmax[k]:
                    pass
                else:
                    isvalid = False
                    break

            if not isvalid:
                if style[0:3].upper() == "INC":
                    todel.append(i)
                    #print(f"i:{i} k:{k} thisv:{thisv}")
            else:
                if style[0:3].upper() == "EXC":
                    todel.append(i)
                    #print(f"i:{i} k:{k} thisv:{thisv}")
        if delete:
            self.delete_sites_by_inds(todel)
        return todel


    def assert_selective_dynamic(self, vmin, vmax, by="coords", style4False = [False, False, False]):
        selective_dynamics = []
        for i, site in enumerate(self.struct.sites):
            if by == "coords":
                thisv = site.coords
            else:
                thisv = site.frac_coords
            if thisv[2] > vmax or thisv[2] < vmin:
                selective_dynamics.append(style4False)
            else:
                selective_dynamics.append([True, True, True])
        selective_dynamics = np.array(selective_dynamics)
        self.struct.add_site_property("selective_dynamics", selective_dynamics)


    def get_surface_scan(self, nx, ny, xrange, yrange):
        fcent, cent = self.find_center(zero_coords=True, thres=[0.1, 0.1, 0.1])
        list_inddict = []
        list_myPOSCAR = []
        for ix in range(nx):
            for iy in range(ny):
                tmppos = self.deepcopy()
                a = ix * xrange / (nx - 1)
                b = iy * yrange / (ny - 1)
                c = 0.0
                shifts = np.array([a, b, c])
                shifts = fracts2coords(shifts, tmppos.struct.lattice)
                for i in range(len(tmppos.struct.sites)):
                    z = tmppos.struct.sites[i].coords[2]
                    if z >= cent[2] - 0.1:
                        # a = (z-zstart)/(zend-zstart)
                        a = 1.0
                        tmppos.struct.sites[i].coords += a * shifts
                        tmppos.struct.sites[i].coords = coords_pbc(tmppos.struct.sites[i].coords, tmppos.struct.lattice)
                    else:
                        pass
                list_myPOSCAR.append(tmppos)
                inddict = {"ix": ix, "iy": iy}
                list_inddict.append(inddict)
        return list_myPOSCAR, list_inddict

    def get_molecule_scan(self, scales):
        list_myPOSCAR = []
        for i in range(len(scales)):
            tmppos = self.deepcopy()
            app_scale = scales[i]
            tmppos.scale_struct(app_scale, style=1)
            list_myPOSCAR.append(tmppos)
        return list_myPOSCAR

    def get_distortions(self, distortions, distorttype):
        list_myPOSCAR = []
        for i in range(len(distortions)):
            tmppos = self.deepcopy()
            app_strain = distortions[i]
            tmppos.distortion_struct(app_strain, distorttype)
            list_myPOSCAR.append(tmppos)
        return list_myPOSCAR

    def get_AIMD(self, temp):
        thermal_exp = self.find_thermal_expansion(temp)
        self.scale_struct(1.0 + thermal_exp, style=0)

    def create_edge_dislocation(self, burgerm, nedges=1, fy_start=None, add_vacuum=False, lvac=20.0):
        self.zero_coords(style=1)
        fthres = coords2fracts(np.array([-0.1, -0.1, -0.1]), self.struct.lattice)
        fyshift_lower = [0.0, burgerm/2.0 + 0.1, 0.0]
        fyshift_lower = coords2fracts(np.array(fyshift_lower), self.struct.lattice)
        fyshift_upper = [0.0, burgerm/2.0 - 0.1, 0.0]
        fyshift_upper = coords2fracts(np.array(fyshift_upper), self.struct.lattice)
        if nedges == 1:
            if isinstance(fy_start, float):
                fy_start = [fy_start]
            else:
                fy_start = [0.5]
            zmin = [0.5 + fthres[2]]
            zmax = [1.0]
        else:
            if isinstance(fy_start, float):
                fy_start = [fy_start, fy_start + 0.5]
            else:
                fy_start = [0.25, 0.75]
            zmin = [0.5 + fthres[2], 0 + fthres[2]]
            zmax = [1.0, 0.5 + fthres[2]]

        for i in range(nedges):
            vmin = [fthres[0], fy_start[i] - fyshift_lower[1], zmin[i]]
            vmax = [1.0, fy_start[i] + fyshift_upper[1], zmax[i]]
            todel = self.select_by(vmin, vmax, by="frac_coords", style="EXCLUDE", delete=True)

        newmatrix = copy.deepcopy(self.struct.lattice.matrix)
        scale = (self.struct.lattice.lengths[1] - 0.5 * nedges * burgerm)/self.struct.lattice.lengths[1]
        newmatrix[1, :] *= scale
        self.modify_lattice(newmatrix, style=0)
        if add_vacuum:
            self.add_vacuum(lvac=lvac, direction=2, center_coords=True,
                                      zero_coords=True, thres=[0.1, 0.1, 0.1])


    def create_screw_dislocation(self, burgerm, nscrews=1, style="bcc",
                                 add_vacuum=False, lvac=20.0):
        '''
        for bcc
        a = [1, -1, 0]
        b = [1, 1, -2]
        c = [1, 1, 1]/2
        for fcc
        a = [1, 1, 1]
        b = [1, 1, -2]/2
        c = [1, -1, 0]/2
        '''
        self.zero_coords(style=1)
        if style == "bcc":
            lattpara = 2.0 * burgerm / np.sqrt(3)
            lenatom = lattpara * np.sqrt(6) / 6.0
            nlayers_del = 2.0
            glide = 1
        elif style == "fcc":
            lattpara = 2.0 * burgerm / np.sqrt(2)
            lenatom = lattpara * np.sqrt(6) / 2.0 / 6.0
            nlayers_del = 3.0
            glide = 0
        else:
            raise ValueError("Only styles of bcc and fcc are coded!")

        ifchopatoms = False
        if nscrews == 1:
            if self.struct.lattice.is_orthogonal:
                ifchopatoms = True
                burgerms = [burgerm]
                start_positions = []
                start_positions.append(np.dot(np.array([0.5, 0.5, 0.5]), self.struct.lattice.matrix))
        elif nscrews == 2:
            burgerms = [burgerm, -burgerm]
            start_positions = []
            start_positions.append(np.dot(np.array([0.5, 0.25, 0.5]), self.struct.lattice.matrix))
            start_positions.append(np.dot(np.array([0.5, 0.75, 0.5]), self.struct.lattice.matrix))
        elif nscrews == 4:
            burgerms = [burgerm, -burgerm, -burgerm, burgerm]
            start_positions = []
            start_positions.append(np.dot(np.array([0.25, 0.25, 0.5]), self.struct.lattice.matrix))
            start_positions.append(np.dot(np.array([0.25, 0.75, 0.5]), self.struct.lattice.matrix))
            start_positions.append(np.dot(np.array([0.75, 0.25, 0.5]), self.struct.lattice.matrix))
            start_positions.append(np.dot(np.array([0.75, 0.75, 0.5]), self.struct.lattice.matrix))

        for iscrew in range(nscrews):
            thisb = burgerms[iscrew]
            start_position = start_positions[iscrew]
            for i in range(len(self.struct.sites)):
                thiscoords = self.struct.sites[i].coords
                x = thiscoords[0] - start_position[0]
                y = thiscoords[1] - start_position[1]
                if glide == 0:
                    angle = np.arctan2(y, x)
                else:
                    angle = np.arctan2(x, y)

                disp = -0.5 * thisb * angle / pi
                thiscoords[2] += disp

                self.struct.sites[i].coords = thiscoords
                fcoords = coords2fracts(thiscoords, self.struct.lattice)
                self.struct.sites[i].frac_coords = normalize_fract_coords(fcoords, style=1)

        if ifchopatoms:
            vmin = coords2fracts(np.array([-0.1, -0.1, -0.1]), self.struct.lattice)
            fyshift = [0.0, (nlayers_del + 0.5) * lenatom, 0.0]
            fyshift = coords2fracts(fyshift, self.struct.lattice)
            vmax = [1.0, 1.0 - fyshift[1], 1.0]
            self.select_by(vmin, vmax, by="frac_coords", style="INCLUDE")
            newmatrix = copy.deepcopy(self.struct.lattice.matrix)
            scale = (self.struct.lattice.lengths[1] - nlayers_del * lenatom) / self.struct.lattice.lengths[1]
            newmatrix[1, :] *= scale
            self.modify_lattice(newmatrix, style=1)
        if add_vacuum:
            self.add_vacuum(lvac=lvac, direction=0, center_coords=True,
                                zero_coords=True, thres=[0.1, 0.1, 0.1])


    @staticmethod
    def load_screw_dislocation(lattpara, style='bcc', add_vacuum=False, lvac=20.0, direction=0):
        if style == 'bcc':
            fname = 'bcc_screw.POSCAR'
        elif style == 'fcc':
            fname = 'fcc_screw.POSCAR'
        elif style == 'hcp':
            fname = 'hcp_screw.POSCAR'
        fname = os.path.join(os.path.dirname(__file__), fname)
        thisPOS = myPOSCAR.from_file(fname, sort=False)
        app_scale = lattpara/3.0
        thisPOS.scale_struct(app_scale, style=0)
        if add_vacuum:
            thisPOS.add_vacuum(lvac=lvac, direction=direction, center_coords=True,
                                zero_coords=True, thres=[0.1, 0.1, 0.1])
        return thisPOS


class myPOSCARs:
    def __init__(self, struct1, struct2, sort=False):
        self.mypos1 = myPOSCAR(struct1, sort=sort)
        self.mypos2 = myPOSCAR(struct2, sort=sort)

    @classmethod
    def from_file(cls, fname1, fname2, sort=False):
        struct1 = Structure.from_file(fname1)
        struct2 = Structure.from_file(fname2)
        return cls(struct1, struct2, sort=sort)

    @staticmethod
    def to_file(mypos, outfold, fname="POSCAR"):
        p = Poscar(mypos.struct)
        p.write_file(os.path.join(outfold, fname))

    def linear_interpolate(self, nimages, thres=[0.1, 0.1, 0.1]):
        '''
        normally used for NEB
        :param nimages: number of images, self.mypos1 is initial, mypos2 is final
        :param thres: cartesian tolerance
        :return: a list of myPOSCARs including initial and final
        '''
        thres = np.array(thres)
        self.mypos1.zero_coords(thres=thres, style=2)
        self.mypos2.zero_coords(thres=thres, style=2)

        list_myPOSCAR = []
        for im in range(0, nimages+2):
            b = im/(nimages+1)
            a = (nimages+1-im)/(nimages+1)
            tmppos = self.mypos1.deepcopy()
            for i in range(len(tmppos.struct.sites)):
                tmppos.struct.sites[i].coords = (a * self.mypos1.struct.sites[i].coords
                                           + b * self.mypos2.struct.sites[i].coords)
            list_myPOSCAR.append(tmppos)
        return list_myPOSCAR

    def merge(self, translation=None, rotation=None, depress=1, check_distance=False,
              modify_lattice=False, newmatrix=None, style=0):
        species = np.array([])
        coords = []
        for i, site in enumerate(self.mypos1.struct.sites):
            species = np.append(species, [site.species])
            coords.append(site.frac_coords)
        if rotation is not None:
            rotmat = generate_rotation_matrix(rotation, Ang_Format="DEGREE")
        if translation is not None:
            lengths = list(self.mypos1.struct.lattice.lengths)
            translation= np.array(translation)
            if isinstance(depress, int):
                translation[depress] += lengths[depress]/2.0
        mindis = 30.0
        for i, site in enumerate(self.mypos2.struct.sites):
            species = np.append(species, [site.species])
            thiscoords = copy.deepcopy(site.coords)
            if rotation is not None:
                thiscoords = np.dot(thiscoords, rotmat)
            if translation is not None:
                thiscoords += translation
            f = coords2fracts(thiscoords, self.mypos1.struct.lattice)
            coords.append(f)
            if check_distance:
                mincoords_2 = None
                mincoordss_1 = []
                thisds = []
                ismin = False
                for j, jsite in enumerate(self.mypos1.struct.sites):
                    cs = thiscoords - jsite.coords
                    d = distance_pbc(cs, self.mypos1.struct.lattice)
                    if d < 2.0:
                        mincoordss_1.append(jsite.coords)
                        thisds.append(d)
                    if d < mindis:
                        mindis = d
                        ismin = True
                if ismin:
                    mincoords_2 = site.coords
        if check_distance:
            print("--- distance check --- ")
            print("it will help to decide shift of mypos2")
            print(f"minmindist:{mindis}")
            print(f"coords in mypos2:{mincoords_2}")
            print(f"list of coords in mypos1:{mincoordss_1}")
            print(f"list of distance:{thisds}")

        finstr = Structure(self.mypos1.struct.lattice, species, np.array(coords))
        outpos = myPOSCAR(finstr, sort=False)
        if modify_lattice:
            outpos.modify_lattice(newmatrix, style=style)

        return outpos

    def append(self, direction=2):
        species = np.array([])
        coords = []
        newmatrix = copy.deepcopy(self.mypos1.struct.lattice.matrix)
        for i, site in enumerate(self.mypos1.struct.sites):
            species = np.append(species, [site.species])
            coords.append(site.coords)

        newlatt = Lattice(newmatrix)
        if isinstance(direction, int):
            for j in range(3):
                newmatrix[direction][j] += self.mypos2.struct.lattice.matrix[direction][j]
            newlatt = Lattice(newmatrix)
            scale1 = self.mypos1.struct.lattice.lengths[direction]/newlatt.lengths[direction]
            scale2 = self.mypos2.struct.lattice.lengths[direction]/newlatt.lengths[direction]

        for i, site in enumerate(self.mypos2.struct.sites):
            species = np.append(species, [site.species])
            if isinstance(direction, int):
                fcoords = site.frac_coords
                fcoords[direction]   = scale1 + scale2 * fcoords[direction]
                coords = fracts2coords(fcoords, newlatt)
            else:
                coords = site.coords
            coords.append(coords)
        finstr = Structure(Lattice(newmatrix), species, np.array(coords))
        outpos = myPOSCAR(finstr, sort=False)
        return outpos


class myINCAR:
    def __init__(self, fname):
        with open(Input_Path + "/" + fname, 'r') as f:
            self.lines = f.readlines()
        self.nlines = len(self.lines)

    @staticmethod
    def get_INCAR_U_strs(Alist, Blist):
        A_U = {"Gd": 4.6, "Tb": 5.0, "Dy": 5.0, "Ho": 4.9, "Er": 4.2, "Yb": 3.0}
        B_U = {"Ti": 4.03, "Zr": 3.64}

        sLDAUL = ""
        sLDAUU = ""
        sLDAUJ = ""
        for A in Alist:
            sLDAUL += " 3"
            if A in A_U:
                sLDAUU += " " + str(A_U[A])
            else:
                sLDAUU += " 0.0"
            sLDAUJ += " 0"

        for B in Blist:
            sLDAUL += " 2"
            if B in B_U:
                sLDAUU += " " + str(B_U[B])
            else:
                sLDAUU += " 0.0"
            sLDAUJ += " 0"

        sLDAUL += " -1"
        sLDAUU += " 0.0"
        sLDAUJ += " 0"

        Ustrdict = {"LDAUL": sLDAUL, "LDAUU": sLDAUU, "LDAUJ": sLDAUJ}
        return Ustrdict

    @staticmethod
    def get_MAGMOM(natoms, magmoms):
        magmom = ""
        for i in range(len(natoms)):
            n = natoms[i]
            mmom = magmoms[i]
            magmom += " " + str(n) + "*" + str(mmom)
        MAGMOMdict = {"MAGMOM": magmom}
        return MAGMOMdict

    def reset_parameters(self, **kwargs):
        if kwargs:
            nlines = self.nlines
            for k in kwargs:
                v = kwargs[k]
                isreplaced = False
                for iline in range(nlines-1, -1, -1):
                    line = self.lines[iline]
                    if str(k) + " =" in line:
                        if not isreplaced:
                            self.lines[iline] = str(k) + " = " + str(v) + "\n"
                            isreplaced = True
                if not isreplaced:
                    self.lines.append(str(k) + " = " + str(v) + "\n")
                    self.nlines += 1

    def to_file(self, outfold):
        with open(outfold + "/INCAR", 'w') as f:
            for line in self.lines:
                f.write(line)


class myPOTCAR:
    def __init__(self, symbols):
        self.symbols = symbols

    def to_file(self, outfold):
        totalpotcar = os.path.join(outfold, 'POTCAR')
        with open(totalpotcar, 'w') as f:
            for symbol in self.symbols:
                thispotcar = os.path.join(POTCAR_Path, "POTCAR." + symbol)
                with open(thispotcar, 'r') as fr:
                    for line in fr:
                        f.write(line)


class myKPOINTS:
    def __init__(self, fname):
        with open(Input_Path + "/" + fname, 'r') as f:
            self.lines = f.readlines()


    def to_file(self, outfold):
        with open(outfold + "/KPOINTS", 'w') as f:
            for line in self.lines:
                f.write(line)

    def set_standard_density(self, latt, minprod=26.0, minmin=22.0):
        thislens = latt.lengths

        thisstr = ""
        for i in range(len(thislens)):
            a = thislens[i]
            n = minprod / a
            n = int(n) + 1
            if n * a < minmin: n += 1
            thisstr += " " + str(n)
        self.lines[3] = thisstr

