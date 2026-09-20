#!/usr/bin/env python3
"""Convert an old NAMELIST-format LEC input.dat to the "key = value" format.

Usage:
    etc/convert_namelist_input.py OLD_input.dat [NEW_input.dat]

Without a second argument the result is printed to stdout. Values are copied
verbatim (Fortran literals such as 1.0d21 are accepted by the new parser).
Keys missing from the old deck are omitted, so the code defaults apply.
"""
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
    ("pp",         "pulse_length",     "Laser", "[m]"),
    ("sp",         "spot_size",        "Laser", "waist radius (1/e2) [m]"),
    ("Ev",         "electron_energy",  "Electron beam", "initial kinetic energy [eV]"),
    ("alpha",      "beam_size",        "Electron beam", "transverse beam size [m]; 0 = single electron"),
    ("enum",       "electron_number",  "Electron beam", "electrons per shot"),
    ("bin",        "energy_bin",       "Electron beam", "spectrum energy bin [eV]"),
    ("shot",       "num_shots",        "Electron beam", ""),
    ("inc_ang",    "incident_angle",   "Electron beam", "[degree]"),
    ("xinit",      "initial_position", "Configuration", ""),
    ("rmass",      "mass_ratio",       "Configuration", ""),
    ("sigmax",     "beam_sigma_x",     "Configuration", ""),
    ("sigmay",     "beam_sigma_y",     "Configuration", ""),
    ("sigmaz",     "beam_sigma_z",     "Configuration", ""),
    ("iconR",      "pusher",           "Physical processes", "Lorentz, Sokolov, Landau_Lifshitz, Stochastic"),
    ("QED",        "enable_qed",       "Physical processes", ""),
    ("ipl",        "polarization",     "Physical processes", "0 linear, 1 circular"),
    ("shape",      "pulse_shape",      "Physical processes", "0 Gaussian, 1 paraxial 5th order"),
    ("OutRad",     "calculate_radiation", "Physical processes", ""),
    ("OutPairs",   "output_pairs",     "Physical processes", ""),
    ("loadpar",    "load_particles",   "Particle loading and seeds", ""),
    ("loadseed",   "load_seed",        "Particle loading and seeds", ""),
    ("qedseed",    "qed_seed",         "Particle loading and seeds", ""),
    ("background", "background_field", "Particle loading and seeds", ""),
]
OLD = {old.lower(): (old, new, sec, com) for old, new, sec, com in KEYMAP}

# old integer codes -> new values
PUSHERS = {"0": "Lorentz", "1": "Sokolov", "2": "Landau_Lifshitz", "3": "Stochastic"}
# old 0/1 flags that are now logicals
LOGICALS = {"QED", "OutRad", "OutPairs", "loadpar"}
# old keys with no counterpart left: dropped, with a note on stderr
OBSOLETE = {"photons": "photons: emitted photon energies are always binned "
            "into dist_ph###.dat by the Stochastic pusher"}


def translate(old, val):
    if old == "iconR":
        if val not in PUSHERS:
            raise SystemExit(f"error: unknown iconR value {val!r}")
        return PUSHERS[val]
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


def render(values):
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
