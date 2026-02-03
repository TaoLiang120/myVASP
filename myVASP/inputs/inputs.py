import copy
import itertools
import os
import warnings

import numpy as np
from numpy import pi
from pymatgen.core.composition import Composition
from pymatgen.core.lattice import Lattice
from pymatgen.core.periodic_table import Element, get_el_sp
from pymatgen.core.sites import PeriodicSite
from pymatgen.core.operations import SymmOp
from pymatgen.core.structure import Structure
from pymatgen.io.lammps.data import LammpsData
from pymatgen.io.vasp.inputs import Poscar
from pymatgen.symmetry.analyzer import (
    SpacegroupAnalyzer,
)

from myVASP.elastic.distortion import Distortion
from myVASP.myglobal import config_vars
from myVASP.myglobal import coords_pbc, distance_pbc, to_half_matrix, generate_rotation_matrix
from myVASP.myglobal import normalize_fract_coords, coords2fracts, fracts2coords
from myVASP.myglobal import myElements, myAtomicVolumes, myZVALs, myAmorphous

#Input_Path = config_vars["Input_Path"]
#POTCAR_Path = config_vars["POTCAR_Path"]
#Work_Path = config_vars["Work_Path"]

def standardize_lattice_matrix(lattmatrix, origin=(0.0, 0.0, 0.0)):
    latt = Lattice(lattmatrix)
    a, b, c = latt.abc
    xlo, ylo, zlo = origin
    xhi = a + xlo
    m = latt.matrix
    xy = np.dot(m[1], m[0] / a)
    yhi = np.sqrt(b ** 2 - xy ** 2) + ylo
    xz = np.dot(m[2], m[0] / a)
    yz = (np.dot(m[1], m[2]) - xy * xz) / (yhi - ylo)
    zhi = np.sqrt(c ** 2 - xz ** 2 - yz ** 2) + zlo

    newmatrix = [[xhi - xlo, 0, 0], [xy, yhi - ylo, 0], [xz, yz, zhi - zlo]]
    rot_matrix = np.linalg.solve(newmatrix, m)
    symmop = SymmOp.from_rotation_and_translation(rot_matrix, origin)
    return newmatrix, symmop

def find_symmop_lattices(target, lattice):
    translation = (0, 0, 0)
    a1, b1, c1 = target.abc
    a2, b2, c2 = lattice.abc
    m1 = target.matrix
    m2 = copy.deepcopy(lattice.matrix)
    r1 = a2 / a1
    r2 = b2 / b1
    r3 = c2 / c1
    m2[0] /= r1
    m2[1] /= r2
    m2[2] /= r3
    rot_matrix = np.linalg.solve(m2, m1)
    symmop = SymmOp.from_rotation_and_translation(rot_matrix, translation)
    return symmop

class myPOSCAR:
    def __init__(self, struct, sort=True):
        self.struct = struct
        self.sort = sort
        self.get_struct_basic_info(sort=self.sort)

    def get_struct_basic_info(self, sort=True):
        if sort:
            self.struct = self.struct.get_sorted_structure()
        self.site_symbols = [site.specie.symbol for site in self.struct]
        self.symbols = [a[0] for a in itertools.groupby(self.site_symbols)]
        self.nsite_symbols = [len(tuple(a[1])) for a in itertools.groupby(self.site_symbols)]
        self.natoms = len(self.struct.sites)
        self.neles = len(self.symbols)
        full_formula = ""
        for i in range(self.neles):
            full_formula += self.symbols[i] + str(self.nsite_symbols[i])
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

    def to_file(self, fname="POSCAR", direct=True, significant_figures=16):
        """
        :param fname: filename
        :param direct: fractional or Catesian coordinates
        :param significant_figures: number of fractionnal digits
        :return: None
        """
        p = Poscar(self.struct)
        p.write_file(fname, direct=direct, significant_figures=significant_figures)

    def to_lmpdata(self, fname, atom_style="atomic", is_sort=False, distance=8, velocity=8, charge=4):
        thislmp = LammpsData.from_structure(self.struct, atom_style=atom_style, is_sort=is_sort)
        thislmp.write_file(fname, distance=distance, velocity=velocity, charge=charge)

    def to_standard_lattice(self):
        newmatrix, symmop = standardize_lattice_matrix(self.struct.lattice.matrix)
        newlatt = Lattice(newmatrix)
        for i in range(len(self.struct.sites)):
            self.struct.sites[i].coords = symmop.operate_multi(self.struct.sites[i].coords)
            self.struct.sites[i].frac_coords = coords2fracts(self.struct.sites[i].coords, newlatt)
        self.struct.lattice = Lattice(newmatrix)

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
        """
        :return: primitive myPOSCAR
        """
        primstr = self.struct.get_primitive_structure()
        outpos = myPOSCAR(primstr, sort=False)
        return outpos

    def add_site_property(self, site_prop, vals):
        ###site_prop = 'selective_dynamics'
        self.struct.add_site_property(site_prop, vals)

    def make_supercell(self, supercell):
        self.struct.make_supercell(supercell)
        self.to_standard_lattice()
        self.get_struct_basic_info(sort=self.sort)

    def delete_sites_by_inds(self, inds):
        if isinstance(inds, int) or isinstance(inds, np.int_):
            inds = [inds]
        elif isinstance(inds, np.ndarray):
            inds = list(inds)
        elif isinstance(inds, list):
            pass
        else:
            raise ValueError(f"The input {inds} is not valid!")
        inds = list(set(inds))
        #print(f"inds:{inds}")
        for i in sorted(inds, reverse=True):
            self.struct.__delitem__(i)
        self.get_struct_basic_info(sort=self.sort)

    ### for insert, append, replace, sort, replace_species, please read corresponding functions in pymatgen Structure
    def insert(self, i, species, coords,
               is_cartesian=False, validate_proximity=False, properties=None, DISTANCE_TOLERANCE=0.5):
        if not is_cartesian:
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
        self.get_struct_basic_info(sort=self.sort)

    def append(self, species, coords, is_cartesian=False, validate_proximity=False, properties=None):
        self.insert(self.natoms, species, coords,
                    is_cartesian=is_cartesian,
                    validate_proximity=validate_proximity, properties=properties)

    def replace(self, i, species, coords=None, is_cartesian=False, properties=None):
        if coords is None:
            frac_coords = self.struct.sites[i].frac_coords
        elif is_cartesian:
            frac_coords = self.struct._lattice.get_fractional_coords(coords)
        else:
            frac_coords = coords  # type: ignore

        new_site = PeriodicSite(species, frac_coords, self.struct._lattice, properties=properties)
        self.struct._sites[i] = new_site
        self.get_struct_basic_info(sort=self.sort)

    def offset(self, i, ioffset):
        """
        :param i: int
        :param ioffset: 1 or -1
        """
        el = self.struct.sites[i].species.elements[0]
        thisZ = el.Z
        thisZ += ioffset
        newel = Element.from_Z(thisZ)
        self.replace(i, newel.symbol)

    def sort(self, key=None, reverse=False):
        self.struct._sites.sort(key=key, reverse=reverse)
        self.get_struct_basic_info(sort=False)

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
        self.get_struct_basic_info(sort=self.sort)

    def find_cubic_lattice_parameter(self, global_elements=myElements, global_atomicvolumes=myAtomicVolumes):
        vtot = 0
        for i in range(len(self.symbols)):
            sym = self.symbols[i]
            n = self.nsite_symbols[i]
            j = global_elements.index(sym)
            v = global_atomicvolumes[j]
            vtot += v * n
        a = np.power(vtot, 1.0 / 3.0)
        return a

    def get_magmom_list(self, global_symbols, init_magmoms):
        """
        :param global_symbols: your overall symbols of interest
        :param init_magmoms: init MAGMOM for your global_symbols
        :return: magmom list for this myPOSCAR used for myINCAR.get_MAGMOM()
        """
        magmom_list = []
        for sym in self.symbols:
            isym = global_symbols.index(sym)
            magmom_list.append(init_magmoms[isym])
        return magmom_list

    def get_gamma_list(self, global_symbols, init_gammas):
        """
        :param global_symbols: your overall symbols of interest
        :param init_gammas: initial GAMMAs for your global_symbols
        :return: gamma list for this myPOSCAR used for myINCAR.get_LANGEVIN_GAMMA()
        """
        gamma_list = []
        for sym in self.symbols:
            isym = global_symbols.index(sym)
            gamma_list.append(init_gammas[isym])
        return gamma_list

    def get_ZVAL(self, global_symbols, zvals):
        z = 0
        for sym in self.symbols:
            isym = global_symbols.index(sym)
            z += zvals[isym]
        return z

    def modify_atoms(self, translation=None, rotation=None, is_cartesian=True, inds=None, symbol=None):
        if inds is None:
            inds = np.arange(self.natoms, dtype=int)
        elif isinstance(inds, int) or isinstance(inds, np.int_):
            inds = [inds]

        if rotation is None:
            rot_matrix = np.eye(3, dtype=float)
        else:
            rot_matrix = np.array(rotation)
            if rot_matrix.shape == (3, 3):
                pass
            elif rot_matrix.shape == (3,):
                rot_matrix = generate_rotation_matrix(rot_matrix, Ang_Format="DEGREE")
                rot_matrix = rot_matrix.T

        if translation is not None:
            origin = np.array(translation)
            if not is_cartesian:
                origin = np.dot(origin,  self.struct.lattice.matrix)
        else:
            origin = np.zeros(3, dtype=float)

        symmop = SymmOp.from_rotation_and_translation(rot_matrix, origin)
        for i in range(len(inds)):
            ind = inds[i]
            thiscoords = copy.deepcopy(self.struct.sites[ind].coords)
            thiscoords = symmop.operate_multi(thiscoords)

            f = coords2fracts(thiscoords, self.struct.lattice)
            self.struct.sites[ind].coords = thiscoords
            self.struct.sites[ind].frac_coords = f

            if isinstance(symbol, str):
                self.struct.sites[ind].species = Composition(symbol)
            elif isinstance(symbol, list) or isinstance(symbol, np.ndarray):
                self.struct.sites[ind].species = Composition(symbol[i])
            else:
                pass

    def modify_by_symmetry(self, symmop, normalization=True, newlatt=None):
        cart_coords = [site.coords for site in self.struct.sites]
        cart_coords = np.array(cart_coords)
        new_coords = symmop.operate_multi(np.array(cart_coords))

        orgmin = np.array([np.min((cart_coords.T)[0]), np.min((cart_coords.T)[1]), np.min((cart_coords.T)[2])])
        newmin = np.array([np.min((new_coords.T)[0]), np.min((new_coords.T)[1]), np.min((new_coords.T)[2])])

        if normalization:
            origin = orgmin - newmin
        else:
            origin = np.zeros(3)
        for i in range(len(self.struct.sites)):
            self.struct.sites[i].coords = new_coords[i] + origin
            if newlatt is not None:
                fcoords = coords2fracts(self.struct.sites[i].coords, newlatt)
                self.struct.sites[i].frac_coords = normalize_fract_coords(fcoords, style=1)
        if newlatt is not None:
            self.struct.lattice = newlatt


    def swap_axes(self, newaxes):
        orgstr = copy.deepcopy(self.struct)
        newmatrix = np.zeros([3, 3])
        for i in range(3):
            for j in range(3):
                newmatrix[i][j] = orgstr.lattice.matrix[newaxes[i]][newaxes[j]]
        newmatrix, symmop = standardize_lattice_matrix(newmatrix)
        newlatt = Lattice(newmatrix)
        for i in range(len(self.struct.sites)):
            for j in range(3):
                self.struct.sites[i].coords[j] = orgstr.sites[i].coords[newaxes[j]]
            self.struct.sites[i].coords = symmop.operate_multi(self.struct.sites[i].coords)
            fcoords = coords2fracts(self.struct.sites[i].coords, newlatt)
            self.struct.sites[i].frac_coords = normalize_fract_coords(fcoords, style=1)
        self.struct.lattice = Lattice(newmatrix)

    def change_site_species(self, symbols, iatoms, inds=None, randomize=False):
        if inds is None:
            inds = np.arange(len(self.struct.sites), dtype=int)
        else:
            inds = np.array(inds)
        if randomize:
            np.random.shuffle(inds)
        iatoms = np.array(iatoms)
        if len(inds) != np.sum(iatoms):
            raise ValueError("Total number in iatoms must be same as length of inds or natoms!")

        cumiatoms = np.cumsum(iatoms)
        for i in range(len(inds)):
            k = inds[i]
            iele = 0
            for j in range(len(cumiatoms)):
                if i < cumiatoms[j]:
                    iele = j
                    break
            self.struct.sites[k].species = Composition(symbols[iele])
        self.get_struct_basic_info(sort=self.sort)

    def modify_lattice(self, newmatrix, style=0):
        #style = 0: keep fractional coords
        #style = 1: keep cartesian coords
        #style = 2: remove fraction >= 1.0 or fraction < 0
        if style == 0:
            newlatt =  Lattice(newmatrix)
            for i in range(len(self.struct.sites)):
                fcoords = self.struct.sites[i].frac_coords
                fcoords = normalize_fract_coords(fcoords, style=1)
                self.struct.sites[i].coords = fracts2coords(fcoords, newlatt)
            self.struct.lattice = Lattice(newmatrix)
        elif style == 1:
            newlatt = Lattice(newmatrix)
            for i in range(len(self.struct.sites)):
                self.struct.sites[i].frac_coords = coords2fracts(self.struct.sites[i].coords, newlatt)
            self.struct.lattice = Lattice(newmatrix)
        elif style == 2:
            newlatt = Lattice(newmatrix)
            self.modify_atoms(translation=[0.001, 0.001, 0.001])
            todel = []
            for i in range(len(self.struct.sites)):
                fcoords = self.struct.sites[i].frac_coords
                #print(f"i:{i} fcoords:{fcoords}")
                fcoords = normalize_fract_coords(fcoords, style=1)
                coords = fracts2coords(fcoords, self.struct.lattice)
                #coords = self.struct.sites[i].coords
                fcoords = coords2fracts(coords, newlatt)
                isvalid = True
                #print(f"i:{i} fcoords:{fcoords}")
                for k in range(3):
                    f = fcoords[k]
                    if f >= 1.0:
                        isvalid = False
                        break
                #print(f"i:{i} isvalid:{isvalid}")
                if not isvalid:
                    todel.append(i)
                self.struct.sites[i].frac_coords = fcoords
            self.struct.lattice = newlatt
            self.delete_sites_by_inds(todel)
            self.modify_atoms(translation=[-0.001, -0.001, -0.001])

    def distort_struct(self, distort, distorttype, dca=0.0, ca0=1.60, crystal="bcc"):
        if distorttype == "EOS":
            da = Distortion.EOS_dis(distort)
        elif distorttype == "EOS4HCP":
            da = Distortion.EOS_dis_hcp(distort, dca, ca0)
        elif distorttype == "TD":
            da = Distortion.tetr_dis(distort)
        elif distorttype == "OD":
            da = Distortion.orth_dis(distort)
        elif distorttype == "MD":
            da = Distortion.mono_dis(distort, crystal=crystal)
        else:
            da = np.eye(3)
            print("Uncoded distorttype!")
        thisbox = Distortion.apply_distortion(da, self.struct.lattice.matrix)
        self.struct.lattice = Lattice(thisbox)
        for i in range(len(self.struct.sites)):
            fcoords = self.struct.sites[i].frac_coords
            self.struct.sites[i].coords = fracts2coords(fcoords, self.struct.lattice)

    def scale_struct(self, app_scale, style=0):
        """
        :param app_scale:
        :param style: {1: scale_catesian and keep box unchanged, else: scale both
        :return:
        """
        orgbox = copy.deepcopy(self.struct.lattice.matrix)
        s0 = 1.0
        s0 *= app_scale
        thislatt = Lattice(s0 * orgbox)
        if style == 1:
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

    def find_thermal_expansion(self, temp, is_amorphous=False):
        fatoms = np.array(self.nsite_symbols) / float(self.natoms)
        texp = 0.0
        for i in range(len(self.symbols)):
            sym = self.symbols[i]
            el = Element(sym)
            f = fatoms[i]
            e = el.__getattr__("coefficient_of_linear_thermal_expansion")
            if not isinstance(e, float):
                e = 0.0
            texp += e * temp * f
            if is_amorphous:
                a = 0
                if sym in myElements:
                    isym = myElements.index(sym)
                    a = myAmorphous[isym]
                texp += f*a
        return texp

    def set_min2zero(self):
        fmins = np.ones(3, dtype=float)
        for i, site in enumerate(self.struct.sites):
            thisf = site.frac_coords
            for k in range(3):
                if thisf[k] < fmins[k]:
                    fmins[k] = thisf[k]

        for i, site in enumerate(self.struct.sites):
            thisf = site.frac_coords - fmins
            self.struct.sites[i].frac_coords = thisf
            self.struct.sites[i].coords = fracts2coords(thisf, self.struct.lattice)

    def zero_coords(self, thres=[0.1, 0.1, 0.1], style=1):
        """
        :param thres: tolerance in Cartesian
        :param style: style = {0: [-0.5, 0.5), 1: [0, 1.0)}. If style=2 and frac_coords>1-fthres, it assigns to -fthres
        :return: None
        """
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
                    if f >= 1.0 - fthres[k]:
                        thisf[k] = f - 1.0
            thiscs = fracts2coords(thisf, self.struct.lattice)
            self.struct.sites[i].coords = thiscs

    def find_center(self, zero_coords=True, thres=[0.1, 0.1, 0.1]):
        if zero_coords:
            self.zero_coords(thres=thres, style=2)
        fcent = np.zeros(3, dtype=float)
        cent = np.zeros(3, dtype=float)
        for i, site in enumerate(self.struct.sites):
            cent += site.coords
            fcent += site.frac_coords
        fcent /= self.natoms
        cent /= self.natoms
        return fcent, cent

    def add_vacuum(self, lvac=20.0, direction=2, center_coords=True, zero_coords=True, thres=[0.1, 0.1, 0.1]):
        if zero_coords:
            self.zero_coords(thres=thres, style=2)
        newmatrix = copy.deepcopy(self.struct.lattice.matrix)
        scale = (self.struct.lattice.lengths[direction] + lvac) / self.struct.lattice.lengths[direction]
        newmatrix[direction, :] *= scale
        newlatt = Lattice(newmatrix)
        shift = np.zeros(3)
        if center_coords:
            shift[direction] += lvac / 2.0
        for i in range(len(self.struct.sites)):
            self.struct.sites[i].coords += shift
            fcoords = coords2fracts(self.struct.sites[i].coords, newlatt)
            self.struct.sites[i].frac_coords = normalize_fract_coords(fcoords, style=1)
        self.struct.lattice = Lattice(newmatrix)

    def select_by_radius(self, radius, depress=1, center=[0.5, 0.5, 0.5], is_cartesian=False,
                        delete=False, delete_style="OUTSIDE", sort=True):
        if not is_cartesian:
            center = np.dot(center, self.struct.lattice.matrix)
        todel = []
        selects = []
        coords = []
        species =[]
        ds = []
        #print(center)
        for i, site in enumerate(self.struct.sites):
            cs = site.coords - center
            if isinstance(depress, int):
                cs[depress] = 0.0
            d = np.linalg.norm(cs)
            if d > radius:
                todel.append(i)
            else:
                selects.append(i)
                coords.append(site.coords)
                ds.append(d)
                species.append(site.species.elements[0].symbol)
            #print(i, cs, d)
            #print("---")
        todel = np.array(todel)
        selects = np.array(selects)
        coords = np.array(coords)
        ds = np.array(ds)
        species = np.array(species)
        if sort:
            isorts = np.argsort(ds)
            ds = ds[isorts]
            coords = coords[isorts]
            selects = selects[isorts]
            species = species[isorts]
        if delete:
            if delete_style[0:3].upper() == "OUT":
                self.delete_sites_by_inds(todel)
            else:
                self.delete_sites_by_inds(selects)
        return selects, coords, ds, species

    def select_by(self, vmin, vmax, by="coords", style="INCLUDE", delete=True):
        #print(f"vmin: {vmin} vmax:{vmax}")
        todel = []
        for i, site in enumerate(self.struct.sites):
            if by == "coords":
                thisv = site.coords
            elif by == "frac_coords":
                thisv = site.frac_coords
            elif by == "species":
                thisv = site.species.elements[0].symbol
            else:
                raise ValueError("Uncoded input for 'by'.")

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
        inds = np.arange(self.natoms, dtype=int)
        selects = np.delete(inds, np.array(todel))
        if delete:
            self.delete_sites_by_inds(todel)
        return selects

    def assert_selective_dynamic(self, inds, style4False=[False, False, False]):
        selective_dynamics = []
        for i, site in enumerate(self.struct.sites):
            if i in inds:
                selective_dynamics.append(style4False)
            else:
                selective_dynamics.append([True, True, True])
        selective_dynamics = np.array(selective_dynamics)
        self.struct.add_site_property("selective_dynamics", selective_dynamics)

    def get_interface_scan(self, nx, ny, xrange, yrange):
        fcent, cent = self.find_center(zero_coords=True, thres=[0.1, 0.1, 0.1])
        list_inddict = []
        list_myPOSCAR = []
        for ix in range(nx):
            for iy in range(ny):
                tmppos = self.deepcopy()
                a = ix * xrange / max((nx - 1), 1)
                b = iy * yrange / max((ny - 1), 1)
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

    def get_distortions(self, distortions, distorttype, dca=0, ca0=1.6, crystal="bcc"):
        list_myPOSCAR = []
        for i in range(len(distortions)):
            tmppos = self.deepcopy()
            app_strain = distortions[i]
            tmppos.distortion_struct(app_strain, distorttype, dca=dca, ca0=ca0, crystal=crystal)
            list_myPOSCAR.append(tmppos)
        return list_myPOSCAR

    def get_AIMD(self, temp, is_amorphous=False):
        a = self.find_cubic_lattice_parameter(global_elements=myElements, global_atomicvolumes=myAtomicVolumes)
        thermal_exp = self.find_thermal_expansion(temp, is_amorphous=is_amorphous)
        thisscale = a * (1.0 + thermal_exp) / np.power(self.struct.lattice.volume, 1.0 / 3.0)
        self.scale_struct(thisscale, style=0)

    def create_edge_dislocation(self, burgerm, nedges=1, fy_start=None, add_vacuum=False, direction=2, lvac=20.0):
        self.zero_coords(style=1)
        fthres = coords2fracts(np.array([-0.1, -0.1, -0.1]), self.struct.lattice)
        fyshift_lower = [0.0, burgerm / 2.0 + 0.1, 0.0]
        fyshift_lower = coords2fracts(np.array(fyshift_lower), self.struct.lattice)
        fyshift_upper = [0.0, burgerm / 2.0 - 0.1, 0.0]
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
            self.select_by(vmin, vmax, by="frac_coords", style="EXCLUDE", delete=True)

        newmatrix = copy.deepcopy(self.struct.lattice.matrix)
        scale = (self.struct.lattice.lengths[1] - 0.5 * nedges * burgerm) / self.struct.lattice.lengths[1]
        newmatrix[1, :] *= scale
        self.modify_lattice(newmatrix, style=0)
        if add_vacuum:
            self.add_vacuum(lvac=lvac, direction=direction, center_coords=True,
                            zero_coords=True, thres=[0.1, 0.1, 0.1])

    def create_screw_dislocation(self, burgerm, nscrews=1, style="bcc", add_vacuum=False, direction=0, lvac=20.0):
        """
        for bcc
        a = [1, -1, 0]
        b = [1, 1, -2]
        c = [1, 1, 1]/2
        for fcc
        a = [1, 1, 1]
        b = [1, 1, -2]/2
        c = [1, -1, 0]/2
        """
        self.zero_coords(style=1)
        glide_types_bcc = [1, 0, 3, 2]
        glide_types_fcc = [0, 1, 2, 3]
        theta = - np.pi / 3
        rotmat4hcp = np.array([[np.cos(theta), -np.sin(theta)],
                            [np.sin(theta), np.cos(theta)]], dtype=float)
        if style == "bcc":
            lattpara = 2.0 * burgerm / np.sqrt(3)
            lenatom = lattpara * np.sqrt(6) / 6.0
            nlayers_del = 2.0
            glide_types = copy.deepcopy(glide_types_bcc)
        elif style == "fcc":
            lattpara = 2.0 * burgerm / np.sqrt(2)
            lenatom = lattpara * np.sqrt(6) / 2.0 / 6.0
            nlayers_del = 3.0
            glide_types = copy.deepcopy(glide_types_fcc)
        else:
            raise ValueError("Only styles of bcc and fcc are coded!")

        ifchopatoms = False
        if nscrews == 1:
            burgerms = [burgerm]
            applied_directions = [True]
            glides = [glide_types[0]]
            start_positions = []
            coords = np.dot(np.array([0.5, 0.5, 0.5]), self.struct.lattice.matrix)
            inds, coords, ds, types = self.select_by_radius(burgerm + 0.1, center=coords, depress=None,
                                                        is_cartesian=True, delete=False, sort=True)
            xyz = coords[0]
            xyz[1] -= burgerm * np.sqrt(2) / 3.0
            xyz[2] -= burgerm / 6.0
            fxyz = np.dot(self.struct.lattice.inv_matrix.T, xyz)
            start_positions.append(fxyz)
            if self.struct.lattice.is_orthogonal:
                ifchopatoms = True
            else:
                ifchopatoms = False
        elif nscrews == 2:
            burgerms = [burgerm, -burgerm]
            applied_directions = [True, False]
            #glides = [glide_types[0], glide_types[2]] #I think it also works
            glides = [glide_types[0], glide_types[0]] #I think it also works
            start_positions = []
            coords = np.dot(np.array([1/3, 2/3, 0.5]), self.struct.lattice.matrix)
            inds, coords, ds, types = self.select_by_radius(burgerm + 0.1, center=coords, depress=None,
                                                        is_cartesian=True, delete=False, sort=True)
            xyz = coords[0]
            #xyz[2] -= burgerm / 6.0
            fxyz = np.dot(self.struct.lattice.inv_matrix.T, xyz)
            start_positions.append(fxyz)
            coords = np.dot(np.array([2/3, 1/3, 0.5]), self.struct.lattice.matrix)
            inds, coords, ds, types = self.select_by_radius(burgerm + 0.1, center=coords, depress=None,
                                                        is_cartesian=True, delete=False, sort=True)
            xyz = coords[0]
            #xyz[2] -= burgerm / 6.0
            fxyz = np.dot(self.struct.lattice.inv_matrix.T, xyz)
            start_positions.append(fxyz)
            isfractional = True
        elif nscrews == 4:
            burgerms = [burgerm, -burgerm, -burgerm, burgerm]
            applied_directions = [True, False, False, True]
            #applied_directions = [True, True, True, True]
            glides = [glide_types[0], glide_types[0], glide_types[0], glide_types[0]]
            start_positions = []

            coords = np.dot(np.array([0.25, 0.25, 0.5]), self.struct.lattice.matrix)
            inds, coords, ds, types = self.select_by_radius(burgerm + 0.1, center=coords, depress=None,
                                                        is_cartesian=True, delete=False, sort=True)
            xyz = coords[0]
            fxyz = np.dot(self.struct.lattice.inv_matrix.T, xyz)
            start_positions.append(fxyz)
            coords = np.dot(np.array([0.25, 0.75, 0.5]), self.struct.lattice.matrix)
            inds, coords, ds, types = self.select_by_radius(burgerm + 0.1, center=coords, depress=None,
                                                        is_cartesian=True, delete=False, sort=True)
            xyz = coords[0]
            fxyz = np.dot(self.struct.lattice.inv_matrix.T, xyz)
            start_positions.append(fxyz)
            coords = np.dot(np.array([0.75, 0.25, 0.5]), self.struct.lattice.matrix)
            inds, coords, ds, types = self.select_by_radius(burgerm + 0.1, center=coords, depress=None,
                                                            is_cartesian=True, delete=False, sort=True)
            xyz = coords[0]
            fxyz = np.dot(self.struct.lattice.inv_matrix.T, xyz)
            start_positions.append(fxyz)
            coords = np.dot(np.array([0.75, 0.75, 0.5]), self.struct.lattice.matrix)
            inds, coords, ds, types = self.select_by_radius(burgerm + 0.1, center=coords, depress=None,
                                                            is_cartesian=True, delete=False, sort=True)
            xyz = coords[0]
            fxyz = np.dot(self.struct.lattice.inv_matrix.T, xyz)
            start_positions.append(fxyz)
        else:
            raise ValueError('Uncoded number of screws.')

        for iscrew in range(nscrews):
            thisb = burgerms[iscrew]
            start_position = start_positions[iscrew]
            applied_direction = applied_directions[iscrew]
            glide = glides[iscrew]
            for i in range(len(self.struct.sites)):
                thiscoords = self.struct.sites[i].frac_coords
                x = thiscoords[0] - start_position[0]
                y = thiscoords[1] - start_position[1]
                if applied_direction:
                    x = thiscoords[0] - start_position[0]
                    y = thiscoords[1] - start_position[1]
                else:
                    x = -(thiscoords[0] - start_position[0])
                    y = -(thiscoords[1] - start_position[1])
                fxyz = [x, y, 0]
                xyz = np.dot(fxyz, self.struct.lattice.matrix)
                x = xyz[0]
                y = xyz[1]
                if not self.struct.lattice.is_orthogonal:
                    if glide >= 2:
                        xy = np.array([x, y])
                        xy = np.dot(rotmat4hcp, xy.T)
                        x = xy[0]
                        y = xy[1]

                if glide == 0:
                    angle = np.arctan2(y, x)
                elif glide == 1:
                    angle = np.arctan2(x, y)
                elif glide == 2:
                    angle = np.arctan2(y, x)
                elif glide == 3:
                    angle = np.arctan2(x, y)

                disp = -0.5 * thisb * angle / pi
                thiscoords = np.dot(thiscoords, self.struct.lattice.matrix)
                thiscoords[2] += disp

                if i == 300:
                    print(f"iscrew: {iscrew} i:{i}")
                    print(f"x:{x} y:{y} angle:{angle} disp:{disp}")
                    print(f"thiscoords_before:{self.struct.sites[i].coords} thiscoords_after:{thiscoords}")
                    print("---")

                self.struct.sites[i].coords = thiscoords
                fcoords = coords2fracts(thiscoords, self.struct.lattice)
                self.struct.sites[i].frac_coords = normalize_fract_coords(fcoords, style=1)

        if ifchopatoms:
            vmin = coords2fracts(np.array([-0.1, -0.1, -0.1]), self.struct.lattice)
            fyshift = [0.0, (nlayers_del + 0.5) * lenatom, 0.0]
            fyshift = coords2fracts(fyshift, self.struct.lattice)
            vmax = [1.0, 1.0 - fyshift[1], 1.0]
            self.select_by(vmin, vmax, by="frac_coords", style="INCLUDE", delete=True)
            newmatrix = copy.deepcopy(self.struct.lattice.matrix)
            scale = (self.struct.lattice.lengths[1] - nlayers_del * lenatom) / self.struct.lattice.lengths[1]
            newmatrix[1, :] *= scale
            self.modify_lattice(newmatrix, style=1)
        if add_vacuum:
            self.add_vacuum(lvac=lvac, direction=direction, center_coords=True,
                            zero_coords=True, thres=[0.1, 0.1, 0.1])

    @staticmethod
    def load_screw_dislocation(lattpara, style='bcc', add_vacuum=False, lvac=20.0, direction=0):
        if style == 'bcc':
            fname = 'bcc_screw.POSCAR'
        elif style == 'fcc':
            fname = 'fcc_screw.POSCAR'
        elif style == 'hcp':
            fname = 'hcp_screw.POSCAR'
        else:
            raise ValueError("The filename to be loaded is not available.")
        fname = os.path.join(os.path.dirname(__file__), fname)
        thisPOS = myPOSCAR.from_file(fname, sort=False)
        app_scale = lattpara / 3.0
        thisPOS.scale_struct(app_scale, style=0)
        if add_vacuum:
            thisPOS.add_vacuum(lvac=lvac, direction=direction, center_coords=True,
                               zero_coords=True, thres=[0.1, 0.1, 0.1])
        return thisPOS

    def linear_interpolate_mypos(self, finpos, nimages, thres=[0.3, 0.3, 0.3]):
        """
        normally used for NEB
        :param finpos: final myPOSCAR, the different atom should be the last atom
        :param nimages: number of images, self is initial, finpos is final
        :param thres: cartesian tolerance
        :return: a list of myPOSCARs including initial and final
        """
        thres = np.array(thres)
        self.zero_coords(thres=thres, style=2)
        finpos.zero_coords(thres=thres, style=2)
        for i in range(len(finpos.struct.sites)):
            fcoords_i = self.struct.sites[i].frac_coords
            fcoords_j = finpos.struct.sites[i].frac_coords
            for m in range(3):
                d = fcoords_i[m] - fcoords_j[m]
                if d > 0.5:
                    fcoords_j[m] += 1.0
                elif d <= -0.5:
                    fcoords_j[m] -= 1.0
            finpos.struct.sites[i].frac_coords = fcoords_j
            finpos.struct.sites[i].coords = fracts2coords(fcoords_j, finpos.struct.lattice)

        list_myPOSCAR = []
        for im in range(0, nimages + 2):
            b = im / (nimages + 1)
            a = (nimages + 1 - im) / (nimages + 1)
            tmppos = self.deepcopy()
            for i in range(len(tmppos.struct.sites)):
                tmppos.struct.sites[i].coords = (a * self.struct.sites[i].coords
                                                 + b * finpos.struct.sites[i].coords)
            list_myPOSCAR.append(tmppos)
        return list_myPOSCAR

    def merge_mypos(self, mypos2, translation=None, rotation=None, depress=1, is_cartesian=True,
                    check_distance=False, rcut=1.5, modify_lattice=False, newmatrix=None, style=0,
                    add_vacuum=False, direction=2, lvac=20.0):
        species = np.array([])
        coords = []
        for i, site in enumerate(self.struct.sites):
            species = np.append(species, [site.species])
            coords.append(site.coords)

        if rotation is None:
            rot_matrix = np.eye(3, dtype=float)
        else:
            rot_matrix = np.array(rotation)
            if rot_matrix.shape == (3, 3):
                pass
            elif rot_matrix.shape == (3,):
                rot_matrix = generate_rotation_matrix(rot_matrix, Ang_Format="DEGREE")
                rot_matrix = rot_matrix.T

        if translation is not None:
            origin = np.array(translation)
            if not is_cartesian:
                origin = np.dot(origin, mypos2.struct.lattice.matrix)
            if isinstance(depress, int):
                lengths = list(self.struct.lattice.lengths)
                origin[depress] += lengths[depress] / 2.0
        else:
            origin = np.zeros(3, dtype=float)

        symmop = SymmOp.from_rotation_and_translation(rot_matrix, origin)
        for i, site in enumerate(mypos2.struct.sites):
            species = np.append(species, [site.species])
            thiscoords = copy.deepcopy(site.coords)
            thiscoords = symmop.operate_multi(thiscoords)
            coords.append(thiscoords)

            if check_distance:
                mincoordss_1 = []
                thisds = []
                for j, jsite in enumerate(self.struct.sites):
                    cs = thiscoords - jsite.coords
                    d = distance_pbc(cs, self.struct.lattice)
                    if d < rcut:
                        mincoordss_1.append(jsite.coords)
                        thisds.append(d)
                if len(thisds) > 0:
                    print("--- distance check --- ")
                    print(f"coords in mypos2:{thiscoords}")
                    print(f"list of coords in mypos1:{mincoordss_1}")
                    print(f"list of distance:{thisds}")

        finstr = Structure(self.struct.lattice, species, np.array(coords), coords_are_cartesian=True)
        outpos = myPOSCAR(finstr, sort=False)
        if modify_lattice:
            outpos.modify_lattice(newmatrix, style=style)

        if add_vacuum:
            outpos.add_vacuum(lvac=lvac, direction=direction, center_coords=True,
                              zero_coords=True, thres=[0.1, 0.1, 0.1])
        return outpos

    def merge_mypos_with_splits(self, mypos2, bondlength,
                                to_center=[0.5, 0.5, 0.5], is_cartesian=False,
                                splits=[-0.25, -0.25, -0.25], rcut=1.0, tolerance=0.3,
                                modify_lattice=False, newmatrix=None, style=0,
                                add_vacuum=False, lvac=20.0, direction=2):
        """
        :param mypos2: myPOSCAR to be inserted
        :param bondlength: bondlength
        :param to_center: the center of mypos2 will move to to_center of substrate (self)
        :param is_cartesian: is to_center cartesian
        :param splits: ratio to bondlength, splits on data to be inserted, on substrate will opposite sign
        :param rcut: rcut to find atoms in substrate of a given atom in mypos2
        :param tolerance: judgement of atoms overlapping. Coordinates of these two atoms will be splitted
        :param modify_lattice: will modify lattice
        :param newmatrix: new box matrix
        :param style: style of modify box
        :param add_vacuum: will add vacuum
        :param lvac: length of vac
        :param direction: direction of adding vacuum
        :return: a new myPOSCAR
        """

        inds, xyzs, ds, types = self.select_by_radius(bondlength + 0.1, depress=None,
                                               center=to_center, is_cartesian=is_cartesian, delete=False, sort=True)
        subcen = xyzs[0]

        inds, xyzs, ds, types = mypos2.select_by_radius(bondlength + 0.1, depress=None,
                                               center=[0.5, 0.5, 0.5], is_cartesian=False, delete=False, sort=True)
        laycen = xyzs[0]

        translation = subcen - laycen
        for i, site in enumerate(mypos2.struct.sites):
            coords = copy.deepcopy(site.coords)
            coords += translation
            inds, xyzs, ds, types = self.select_by_radius(rcut, depress=None,
                                                   center=coords, is_cartesian=True, delete=False)
            if len(ds) > 0:
                if ds[0] < tolerance:
                    for idim in range(3):
                         coords[1] += bondlength * splits[idim]
                         xyzs[0][1] -= bondlength * splits[idim]
                    ind = inds[0]
                    mypos2.struct.sites[i].coords = coords
                    self.struct.sites[ind].coords = xyzs[0]

        species = np.array([])
        coords = []
        for i, site in enumerate(self.struct.sites):
            species = np.append(species, [site.species])
            coords.append(site.coords)
        for i, site in enumerate(mypos2.struct.sites):
            species = np.append(species, [site.species])
            coords.append(site.coords)

        finstr = Structure(self.struct.lattice, species, np.array(coords), coords_are_cartesian=True)
        outpos = myPOSCAR(finstr, sort=False)

        if modify_lattice:
            outpos.modify_lattice(newmatrix, style=style)

        if add_vacuum:
            outpos.add_vacuum(lvac=lvac, direction=direction, center_coords=False,
                              zero_coords=False, thres=[0.1, 0.1, 0.1])
        return outpos

    def append_mypos(self, mypos2, direction=2, lattice_handle="mean", add_vacuum=False, lvac=20.0):
        """
        lattice_handle means how to deal with the rest two lattice vectors: mean is average. Otherwise, uses mypos1
        """
        species = np.array([])
        totcoords = []
        newmatrix = copy.deepcopy(self.struct.lattice.matrix)

        if lattice_handle == "mean":
            vec = copy.deepcopy(newmatrix[direction])
            newmatrix += mypos2.struct.lattice.matrix
            newmatrix /= 2.0
            newmatrix[direction] = vec
            self.modify_lattice(newmatrix, style=0)

            matrix2 = copy.deepcopy(newmatrix)
            matrix2[direction] = copy.deepcopy(mypos2.struct.lattice.matrix[direction])
            mypos2.modify_lattice(matrix2, style=0)

        for i, site in enumerate(self.struct.sites):
            species = np.append(species, [site.species])
            totcoords.append(site.coords)

        newlatt = Lattice(newmatrix)
        scale1 = 0.0
        scale2 = 1.0
        if isinstance(direction, int):
            for j in range(3):
                newmatrix[direction][j] += mypos2.struct.lattice.matrix[direction][j]
            newlatt = Lattice(newmatrix)
            scale1 = self.struct.lattice.lengths[direction] / newlatt.lengths[direction]
            scale2 = mypos2.struct.lattice.lengths[direction] / newlatt.lengths[direction]

        for i, site in enumerate(mypos2.struct.sites):
            species = np.append(species, [site.species])
            if isinstance(direction, int):
                fcoords = site.frac_coords
                fcoords[direction] = scale1 + scale2 * fcoords[direction]
                coords = fracts2coords(fcoords, newlatt)
            else:
                coords = site.coords
            totcoords.append(coords)
        finstr = Structure(Lattice(newmatrix), species, np.array(totcoords), coords_are_cartesian=True)
        outpos = myPOSCAR(finstr, sort=False)

        if add_vacuum:
            outpos.add_vacuum(lvac=lvac, direction=direction, center_coords=False,
                              zero_coords=False, thres=[0.1, 0.1, 0.1])
        return outpos


from myVASP.outputs.outputs import myOUTCAR


class myINCAR:
    def __init__(self, fname, Input_Path):
        self.Input_Path = Input_Path
        with open(self.Input_Path + "/" + fname, 'r') as f:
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

    @staticmethod
    def get_LANGEVIN_GAMMA(GAMMAs):
        gammas = ""
        for i in range(len(GAMMAs)):
            s = GAMMAs[i]
            gammas += " " + str(s)
        LANGEVIN_GAMMA_dict = {"LANGEVIN_GAMMA": gammas}
        return LANGEVIN_GAMMA_dict

    @staticmethod
    def get_MAGMOM_from_OUTCAR(folder, decimals=1):
        out = myOUTCAR(folder)
        magdicts = out.get_magnetisation()
        magstr = ""
        magtot = []
        for i in range(len(magdicts)):
            d = magdicts[i]
            v = round(d["tot"], decimals)
            if i == len(magdicts) - 1:
                magstr += str(v)
            else:
                magstr += str(v) + " "
            magtot.append(v)
        return magstr, np.array(magtot)

    @staticmethod
    def get_NELECT(mypos, icharge):
        z = mypos.get_ZVAL(myElements, myZVALs)
        return z + icharge

    def reset_parameters(self, **kwargs):
        if kwargs:
            nlines = self.nlines
            for k in kwargs:
                v = kwargs[k]
                isreplaced = False
                for iline in range(nlines - 1, -1, -1):
                    line = self.lines[iline]
                    if str(k) + " =" in line:
                        if not isreplaced:
                            if str(v).upper() == "NONE":
                                self.lines[iline] = "#" + str(k) + " = " + str(v) + "\n"
                                isreplaced = True
                            else:
                                self.lines[iline] = str(k) + " = " + str(v) + "\n"
                                isreplaced = True

                if not isreplaced:
                    if str(v).upper() == "NONE":
                        self.lines.append("#" + str(k) + " = " + str(v) + "\n")
                    else:
                        self.lines.append(str(k) + " = " + str(v) + "\n")
                    self.nlines += 1

    def to_file(self, outfold):
        with open(outfold + "/INCAR", 'w') as f:
            for line in self.lines:
                f.write(line)


class myPOTCAR:
    def __init__(self, symbols, POTCAR_Path):
        self.symbols = symbols
        self.POTCAR_Path = POTCAR_Path

    def to_file(self, outfold):
        totalpotcar = os.path.join(outfold, 'POTCAR')
        with open(totalpotcar, 'w') as f:
            for symbol in self.symbols:
                thispotcar = os.path.join(self.POTCAR_Path, "POTCAR." + symbol)
                with open(thispotcar, 'r') as fr:
                    for line in fr:
                        f.write(line)


class myKPOINTS:
    def __init__(self, fname, Input_Path):
        self.Input_Path = Input_Path
        with open(self.Input_Path + "/" + fname, 'r') as f:
            self.lines = f.readlines()
        self.ultra_dense = [70.0, 60.0]
        self.extra_dense = [60.0, 50.0]
        self.very_dense = [50.0, 40.0]
        self.dense = [40.0, 33.0]
        self.normal = [33.0, 26.0]
        self.sparse = [26.0, 22.0]

    def to_file(self, outfold):
        with open(outfold + "/KPOINTS", 'w') as f:
            for line in self.lines:
                f.write(line)

    def custom_kpoints(self, grid=[1,1,1]):
        thisstr = ""
        for i in range(len(grid)):
            thisstr += " " + str(grid[i])
        self.lines[3] = thisstr
    def set_standard_density(self, latt, minprod=26.0, minmin=22.0, style=None):
        if style == "ultra_dense":
            thissett = copy.deepcopy(self.ultra_dense)
        elif style == "extra_dense":
            thissett = copy.deepcopy(self.extra_dense)
        elif style == "very_dense":
            thissett = copy.deepcopy(self.very_dense)
        elif style == "dense":
            thissett = copy.deepcopy(self.dense)
        elif style == "normal":
            thissett = copy.deepcopy(self.normal)
        elif style == "sparse":
            thissett = copy.deepcopy(self.sparse)
        else:
            thissett = [minprod, minmin]

        thislens = latt.lengths
        thisstr = ""
        for i in range(len(thislens)):
            a = thislens[i]
            n = thissett[0] / a
            n = int(n)
            if n * a < thissett[1]: n += 1
            thisstr += " " + str(n)
        self.lines[3] = thisstr
