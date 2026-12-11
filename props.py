
import os
import re
import warnings
from collections import UserDict

import numpy as np
import yaml

kB = 1.3806488e-23  # Boltzmann constant [J/K]


#== Property containers ====================================#
class Prop(UserDict):
    """
    Dict-like container for classifier properties.

    Input properties (e.g., flow rates, dimensions) are stored in self.data.
    Derived properties (listed in the class-level `_derived` dictionary) are
    recomputed from the inputs each time they are accessed, so they never go
    stale (e.g., changing Q for a PMA automatically updates v_bar).

    Supports both dictionary-style (prop['Q']) and attribute-style (prop.Q)
    access. Derived properties cannot be set directly; set inputs instead.
    """
    _derived = {}  # name -> function(prop), overwritten by subclasses

    def __getitem__(self, key):
        if key in self.data:
            return self.data[key]
        if key in self._derived:
            return self._derived[key](self)
        raise KeyError(key)

    def __setitem__(self, key, value):
        if key in self._derived:
            raise KeyError(f"'{key}' is derived from other properties and cannot be set directly.")
        self.data[key] = value

    def __contains__(self, key):
        return key in self.data or key in self._derived

    def __getattr__(self, name):
        if name.startswith('__') or name == 'data':
            raise AttributeError(name)
        try:
            return self[name]
        except KeyError:
            raise AttributeError(f"'{type(self).__name__}' object has no attribute '{name}'") from None

    def __setattr__(self, name, value):
        if name == 'data':
            super().__setattr__(name, value)
        else:
            self[name] = value

    def copy(self):
        new = self.__class__.__new__(self.__class__)
        new.data = self.data.copy()
        return new

    def __repr__(self):
        lines = [f'\r\033[32m{type(self).__name__}:\033[0m']
        for key, val in self.data.items():
            lines.append(f'  \033[34m{key}\033[0m → {val!r}')
        for key in self._derived:
            try:
                val = self[key]
            except Exception:  # e.g., missing inputs
                continue
            if not callable(val):
                lines.append(f'  \033[36m{key}\033[0m → {val!r}  (derived)')
        return '\n'.join(lines)


class PMAProp(Prop):
    """
    Particle mass analyzer (CPMA/APM) properties.

    Derived properties:
        rc       : radius at the gap center [m]
        r_hat    : ratio of electrode radii, r1/r2
        half_gap : half of the gap width [m]
        A        : cross-sectional area of the gap [m^2]
        v_bar    : average flow velocity [m/s]
        D        : function giving the diffusion coefficient from mechanical mobility, D(B)
    """
    _derived = {
        'rc': lambda p: (p['r1'] + p['r2']) / 2,
        'r_hat': lambda p: p['r1'] / p['r2'],
        'half_gap': lambda p: (p['r2'] - p['r1']) / 2,
        'A': lambda p: np.pi * (p['r2'] ** 2 - p['r1'] ** 2),
        'v_bar': lambda p: p['Q'] / p['A'],
        'D': lambda p: (lambda B: kB * p['T'] * B),
    }


class DMAProp(Prop):
    """
    Differential mobility analyzer properties.

    Derived properties:
        bet : ratio of aerosol to sheath flows, (Qs + Qa) / (Qc + Qm)
        del : flow asymmetry, (Qs - Qa) / (Qs + Qa)
        Rd  : theoretical resolution, 1 / bet
    """
    _derived = {
        'bet': lambda p: (p['Qs'] + p['Qa']) / (p['Qc'] + p['Qm']),
        'del': lambda p: (p['Qs'] - p['Qa']) / (p['Qs'] + p['Qa']),
        'Rd': lambda p: 1 / p['bet'],
    }


class AACProp(Prop):
    """
    Aerodynamic aerosol classifier properties.

    Derived properties:
        bet : ratio of aerosol to sheath flows, (Qs + Qa) / (Qsh + Qexh)
        del : flow asymmetry, (Qs - Qa) / (Qs + Qa)
        Rt  : theoretical resolution, 1 / bet
    """
    _derived = {
        'bet': lambda p: (p['Qs'] + p['Qa']) / (p['Qsh'] + p['Qexh']),
        'del': lambda p: (p['Qs'] - p['Qa']) / (p['Qs'] + p['Qa']),
        'Rt': lambda p: 1 / p['bet'],
    }


#== Property constructors ==================================#
def _yaml_loader():
    """
    YAML loader that allows for more variability in scientific notation.
    """
    loader = yaml.SafeLoader
    loader.add_implicit_resolver(
        u'tag:yaml.org,2002:float',
        re.compile(u'''^(?:
         [-+]?(?:[0-9][0-9_]*)\\.[0-9_]*(?:[eE][-+]?[0-9]+)?
        |[-+]?(?:[0-9][0-9_]*)(?:[eE][-+]?[0-9]+)
        |\\.[0-9_]+(?:[eE][-+][0-9]+)?
        |[-+]?[0-9][0-9_]*(?::[0-5]?[0-9])+\\.[0-9_]*
        |[-+]?\\.(?:inf|Inf|INF)
        |\\.(?:nan|NaN|NAN))$''', re.X),
        list(u'-+0123456789.'))
    return loader


def pma(opts='cpma'):
    """
    Get default properties for a particle mass analyzer.

    Parameters
    ----------
    opts : str, optional
        Name of a configuration file in config/pma (default: 'cpma').

    Returns
    -------
    PMAProp
    """
    if opts == 'olfert':
        opts = 'cpma'  # for legacy code

    fn = os.path.join(os.path.dirname(__file__), 'config/pma', opts + '.yaml')
    if os.path.isfile(fn):
        with open(fn) as file:
            prop = yaml.load(file, Loader=_yaml_loader())
    else:
        warnings.warn(f"PMA property set '{opts}' is not available. Reverting to default.")
        prop = {
            'r1': 0.06,  # inner electrode radius [m]
            'r2': 0.061,  # outer electrode radius [m]
            'L': 0.2,  # length of chamber [m]
            'p': 1,  # pressure [atm]
            'T': 293,  # system temperature [K]
            'Q': 3 / 1000 / 60,  # volume flow rate (m ** 3/s) (prev: ~1 lpm)
            'omega_hat': 32 / 33  # ratio of angular speeds
        }

    # -- Default mass-mobility information -------------#
    prop['Dm'] = 3  # mass-mobility exponent
    prop['zet'] = prop['Dm']
    prop['m0'] = 4.7124e-25  # mass-mobility relation density
    # Common alternate: Dm = 2.48 m0 = 2.9280e-24

    return PMAProp(prop)


def update_flow(prop, Q):
    """
    Update the flow rate of a PMA property object.

    For PMAProp objects, v_bar is derived from Q and updates automatically.
    For plain dictionaries, v_bar is recomputed here.
    """
    prop['Q'] = Q
    if not isinstance(prop, Prop) and 'v_bar' in prop:
        prop['v_bar'] = prop['Q'] / prop['A']
    return prop


def dma(*args):
    """
    Get default properties for a differential mobility analyzer.

    Usage: dma(), dma(param), dma(opts_dict), or dma(model, flow).

    Returns
    -------
    DMAProp
    """
    # Parse inputs
    if len(args) == 0:
        opts = {'param': ''}
    elif len(args) == 1:
        if isinstance(args[0], dict):
            opts = dict(args[0])  # copy, to avoid modifying input
        else:
            opts = {'param': args[0]}
    elif len(args) == 2:
        opts = {'param': '', 'model': args[0], 'flow': args[1]}
    else:
        raise ValueError('Too many inputs.')

    # Parameter specs. Default is first option.
    opts['param'] = opts.get('param', '')
    if opts['param'] == 'olfert':
        opts['model'] = '3018'
        opts['flow'] = 'low'
    elif opts['param'] == 'buckley':
        opts['model'] = '3081'
        opts['flow'] = 'low'
    else:
        if opts['param']:
            opts['model'] = opts['param']  # assume param is just the model number

    # Assign defaults
    opts['model'] = opts.get('model', '3018')
    opts['flow'] = opts.get('flow', 'low')

    prop = {
        'model': opts['model'],
        'flow': opts['flow'],
        'T': 293,  # default temperature [K]
        'p': 1,    # default pressure
    }

    # Assign classifier dimensions
    if prop['model'] in ['3018', '3081', '3080']:
        prop['L'] = 0.44369  # length, m
        prop['R1'] = 0.00937  # inner radius, m
        prop['R2'] = 0.01961  # outer radius, m
    elif prop['model'] == 'custom':
        prop.update(opts.get('prop', {}))  # read in from opts

    # Assign flow rates
    if prop['flow'] == 'low':
        prop['Qs'] = 0.3 / 60 / 1000  # Sample flow [m^3/s]
        prop['Qa'] = 0.3 / 60 / 1000  # Aerosol flow [m^3/s]
        prop['Qc'] = 3 / 60 / 1000    # Sheath flow [m^3/s]
        prop['Qm'] = 3 / 60 / 1000    # Exhaust flow [m^3/s]
    elif prop['flow'] == 'high':
        prop['Qs'] = 1.5 / 60 / 1000
        prop['Qa'] = 1.5 / 60 / 1000
        prop['Qc'] = 15 / 60 / 1000
        prop['Qm'] = 15 / 60 / 1000
    elif prop['flow'] == 'buckley':
        prop['Qc'] = 4.89E-3 / 60  # sheath flow [m^3/s]
        prop['Qa'] = 1.02E-3 / 60  # aerosol flow [m^3/s]
        prop['Qs'] = prop['Qa']    # sample flow [m^3/s]
        prop['Qm'] = prop['Qc']    # exhaust flow [m^3/s]

    return DMAProp(prop)


def aac():
    """
    Get default properties for an aerodynamic aerosol classifier.

    Returns
    -------
    AACProp
    """
    prop = {}

    # Default temperature and pressure
    prop['T'] = 293  # default temperature [K]
    prop['p'] = 1    # default pressure [atm]

    # Classifier dimensions
    prop['r1'] = 0.056  # 0.043;
    prop['r2'] = 0.060  # 0.045;
    prop['L'] = 0.206   # 0.21;

    # Low flow
    prop['Qs'] = 0.3 / 60 / 1000  # sample flow (leaving classifier) [m^3/s]
    prop['Qa'] = prop['Qs']       # aerosol flow (entering classifier) [m^3/s]
    prop['Qsh'] = 3 / 60 / 1000   # sheath flow [m^3/s]
    prop['Qexh'] = prop['Qsh'] + prop['Qa'] - prop['Qs']  # outlet sheath [m^3/s]

    # Uncomment the following lines for high flow:
    # prop['Qs'] = 1.5 / 60 / 1000  # sample flow (leaving classifier) [m^3/s]
    # prop['Qa'] = prop['Qs']       # aerosol flow (entering classifier) [m^3/s]
    # prop['Qsh'] = 15 / 60 / 1000  # sheath flow [m^3/s]
    # prop['Qexh'] = prop['Qsh'] + prop['Qa'] - prop['Qs']  # outlet sheath [m^3/s]

    return AACProp(prop)


def elpi(spec=None):
    """
    Get properties of impactors, such as the ELPI.

    Parameters:
    spec (str): Specification type. Default is 'default'.

    Returns:
    dict: A dictionary containing d50 and s50 values.
    """
    if spec is None:
        spec = 'default'

    prop = {}

    if spec in ['default', 'elpi']:
        # Values from Järvinen et al. (2014).
        prop['d50'] = np.array([15.7, 30.4, 54.1, 94.3, 154.,
                                254., 380., 600., 943., 1620,
                                2460, 3640, 5340])
        prop['s50'] = np.array([3.32, 3.65, 3.89, 3.05, 3.62,
                                6.30, 8.43, 7.16, 6.21, 5.32,
                                5.33, 4.14, 3.66])

    return prop
