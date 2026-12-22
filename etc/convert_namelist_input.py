#!/usr/bin/env python3
"""Convert an old NAMELIST-format LEC input.dat to the "key = value" format.

Usage:
    etc/convert_namelist_input.py OLD_input.dat [NEW_input.dat]

Without a second argument the result is printed to stdout. Values are copied
verbatim (Fortran literals such as 1.0d21 are accepted by the new parser).
Keys missing from the old deck are omitted, so the code defaults apply. The
exception is pulse_duration of a paraxial deck without pp, which is written
to keep the old default pulse length of 25 um.
"""
import math
import re
import sys

# old NAMELIST name -> (new key, section, comment)
KEYMAP = [
    ("jobno",      "job_number",       "Time and grid", ""),
    ("ksmax",      "max_steps",        "Time and grid", ""),
    ("div",        "div",              "Time and grid", "Larmor radius / grid separation"),
    ("div2",       "div2",             "Time and grid", "laser wavelength / grid separation"),
    ("SL",         "laser_intensity",  "Laser", "[W/cm2]"),
    ("pw",         "laser_wavelength", "Laser", "[m]"),
    ("pp",         "pulse_duration",   "Laser", "FWHM of intensity [s]"),
    ("sp",         "spot_fwhm",        "Laser", "FWHM diameter of intensity [m]"),
    ("Ev",         "electron_energy",  "Electron beam", "initial kinetic energy [eV]"),
    ("loadpar",    "load_particle_profile", "Electron beam", "single, gaussian, uniform, maxwellian, distribution"),
    ("alpha",      "beam_size",        "Electron beam", "rms beam size in x, y, z (gaussian) [m]"),
    ("enum",       "electron_number",  "Electron beam", "electrons per shot"),
    ("bin",        "energy_bin",       "Electron beam", "spectrum energy bin [eV]"),
    ("shot",       "num_shots",        "Electron beam", ""),
    ("inc_ang",    "incident_angle",   "Electron beam", "[degree]"),
    ("xinit",      "initial_position", "Configuration", ""),
    ("rmass",      "mass_ratio",       "Configuration", ""),
    ("sigmax",     "beam_sigma_z",     "Configuration", ""),
    ("sigmay",     "beam_sigma_x",     "Configuration", ""),
    ("sigmaz",     "beam_sigma_y",     "Configuration", ""),
    ("iconR",      "pusher",           "Physical processes", "Lorentz, Sokolov, Landau_Lifshitz, Stochastic"),
    ("QED",        "enable_qed",       "Physical processes", ""),
    ("ipl",        "polarization",     "Physical processes", "linear or circular"),
    ("shape",      "laser_pulse",      "Physical processes", "wavepacket, gaussian_beam, paraxial (5th order)"),
    ("OutRad",     "calculate_radiation", "Physical processes", ""),
    ("loadseed",   "load_seed",        "Particle loading and seeds", ""),
    ("qedseed",    "qed_seed",         "Particle loading and seeds", ""),
]
OLD = {old.lower(): (old, new, sec, com) for old, new, sec, com in KEYMAP}

# old integer codes -> new values
PUSHERS = {"0": "Lorentz", "1": "Sokolov", "2": "Landau_Lifshitz", "3": "Stochastic"}
SHAPES = {"0": "wavepacket", "1": "paraxial"}
POLARIZATIONS = {"0": "linear", "1": "circular"}
# NAMELIST 0/1 flags that are logicals (true/false) in key = value decks
LOGICALS = {"QED", "OutRad"}
# NAMELIST keys without a counterpart: dropped, with a note on stderr
OBSOLETE = {"photons": "photons: the Stochastic pusher always writes every "
            "emitted photon to photons/data.<node>",
            "background": "background: the static background field is not "
            "supported",
            "outpairs": "OutPairs: pair production is not supported"}


def translate(old, val):
    if old == "iconR":
        if val not in PUSHERS:
            raise SystemExit(f"error: unknown iconR value {val!r}")
        return PUSHERS[val]
    if old == "shape":
        if val.strip() not in SHAPES:
            raise SystemExit(f"error: unknown shape value {val!r}")
        return SHAPES[val.strip()]
    if old == "ipl":
        if val.strip() not in POLARIZATIONS:
            raise SystemExit(f"error: unknown ipl value {val!r}")
        return POLARIZATIONS[val.strip()]
    if old in LOGICALS:
        return "false" if val.strip() == "0" else "true"
    return val


def parse(text):
    if re.search(r"^(<<<<<<<|=======|>>>>>>>)", text, re.M):
        raise SystemExit("error: file contains git merge-conflict markers; "
                         "resolve them first")
    values = {}
    for group in re.findall(r"&PARAM\d+(.*?)&END", text, re.S | re.I):
        for item in group.split(","):
            if "=" not in item:
                continue
            key, val = (s.strip() for s in item.split("=", 1))
            if not key:
                continue
            if key.lower() == "background" and \
                    float(val.lower().replace("d", "e")) != 0.0:
                raise SystemExit("error: background = " + val + " but the "
                                 "background field has been removed")
            if key.lower() == "outpairs" and val != "0":
                raise SystemExit("error: OutPairs = " + val + " but pair "
                                 "production has been removed")
            if key.lower() in OBSOLETE:
                print(f"note: dropping obsolete {OBSOLETE[key.lower()]}",
                      file=sys.stderr)
                continue
            if key.lower() not in OLD:
                raise SystemExit(f"error: unknown NAMELIST variable {key!r}")
            values[key.lower()] = val
    if not values:
        raise SystemExit("error: no &PARAM groups found - not a NAMELIST deck?")
    return values


def profile(values):
    """load_particle_profile of an old deck: loadpar = 1 read the energies
    from load_particle.dat, alpha > 0 loaded a beam, else one electron.
    (The old beam was a grid weighted by exp(-(r/alpha)^2); the gaussian
    profile samples a Gaussian of rms alpha in x, y and z.)"""
    if values.get("loadpar", "0").strip() != "0":
        return "distribution"
    alpha = float(values.get("alpha", "0").lower().replace("d", "e"))
    return "gaussian" if alpha > 0 else "single"


def duration(values):
    """pulse_duration (intensity FWHM [s]) of the old pulse length pp [m]:
    LEC derives L = FWHM c/k back from it, with c = 3e8 m/s and
    k = sqrt(2 ln 2) for the exp(-(eta/L)^2) envelope (shape 0) or
    2 asinh(1) for the sech envelope (shape 1, paraxial). Written with
    full precision, so the run uses the old L."""
    length = float(values["pp"].lower().replace("d", "e"))
    if values.get("shape", "0").strip() == "1":
        k = 2.0 * math.asinh(1.0)
    else:
        k = math.sqrt(2.0 * math.log(2.0))
    return repr(length * k / 3.0e8)


def render(values):
    values = dict(values)
    values["loadpar"] = profile(values)
    if values.get("shape", "0").strip() == "1":
        # the default pulse_duration gives L = 25 um only for shape 0
        values.setdefault("pp", "25.0d-6")
    if "pp" in values:
        values["pp"] = duration(values)
    if "sp" in values:
        # old sp was the waist radius w0; LEC derives w0 = FWHM/sqrt(2 ln 2)
        w0 = float(values["sp"].lower().replace("d", "e"))
        values["sp"] = repr(w0 * math.sqrt(2.0 * math.log(2.0)))
    out = ['# LEC input deck — "key = value" lines, # for comments.',
           "# Converted from NAMELIST format by etc/convert_namelist_input.py."]
    section = None
    for old, new, sec, com in KEYMAP:
        if old.lower() not in values:
            continue
        if sec != section:
            out += ["", f"# --- {sec} ---"]
            section = sec
        line = f"{new:<16} = {translate(old, values[old.lower()])}"
        if com:
            line = f"{line:<30} # {com}"
        out.append(line)
    return "\n".join(out) + "\n"


def main():
    if len(sys.argv) not in (2, 3):
        raise SystemExit(__doc__)
    with open(sys.argv[1]) as f:
        result = render(parse(f.read()))
    if len(sys.argv) == 3:
        with open(sys.argv[2], "w") as f:
            f.write(result)
    else:
        sys.stdout.write(result)


if __name__ == "__main__":
    main()
