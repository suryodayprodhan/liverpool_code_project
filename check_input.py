# Check for formatting error in the Input

import numpy as np

# Optional input section: 'key = value' lines after the blank line that
# follows the main input (file line 20 onwards). Order does not matter.
# Each entry: key -> description used in error messages.
OPTIONAL_KEYS = {
    'V_inter': 'inter-chain coupling (eV), must be > 0',
    'P': 'persistence length (Angstrom), must be > 0',
}

# Optional keys that must be present when a given property is requested
REQUIRED_OPTIONAL = {
    'mobility_3d': ('V_inter', 'P'),
}

MAIN_INPUT_LINES = 18          # lines 0-17: comment, blank, 16 parameters


def parse_optional(lines):
    """
    Parse the optional section (lines[MAIN_INPUT_LINES + 1:]) of an input
    file given as a list of lines. Blank lines and lines starting with '#'
    are skipped; every other line must be 'key = value' with a key from
    OPTIONAL_KEYS and a numeric value. Returns {key: float}.
    Raises ValueError with a message describing the first problem found.
    """
    optional = {}
    for line in lines[MAIN_INPUT_LINES + 1:]:
        s = line.strip()
        if s == '' or s.startswith('#'):
            continue
        if '=' not in s:
            raise ValueError(f"optional input line is not of the form 'key = value': {s!r}")
        key, value = (part.strip() for part in s.split('=', 1))
        if key not in OPTIONAL_KEYS:
            raise ValueError(f"unknown optional input key {key!r}; "
                             f"allowed keys: {', '.join(OPTIONAL_KEYS)}")
        if key in optional:
            raise ValueError(f"optional input key {key!r} is given more than once")
        if not is_float(value):
            raise ValueError(f"value of {key!r} is not a number: {value!r}")
        optional[key] = float(value)
    return optional


def check_optional(lines, properties):
    """
    Validate the optional section against the requested properties.
    Returns 0 if valid, 1 otherwise (printing the reason).
    """
    has_optional = any(line.strip() for line in lines[MAIN_INPUT_LINES + 1:])
    if has_optional and lines[MAIN_INPUT_LINES].strip() != '':
        print('Input error: a blank line must separate the main input from the optional input section')
        return 1

    try:
        optional = parse_optional(lines)
    except ValueError as err:
        print(f'Input error: {err}')
        return 1

    for key, value in optional.items():
        if value <= 0.0:
            print(f'Input error: {key} = {value} is invalid ({OPTIONAL_KEYS[key]})')
            return 1

    for prop, keys in REQUIRED_OPTIONAL.items():
        if prop in properties:
            missing = [key for key in keys if key not in optional]
            if missing:
                print(f"Input error: property '{prop}' requires "
                      f"{', '.join(missing)} in the optional input section "
                      f"(e.g. '{missing[0]} = <value>')")
                return 1

    return 0


def is_integer(s):
    try:
        int(s.strip())
        return True
    except ValueError:
        return False

def is_float(s):
    try:
        float(s.strip())
        return True
    except ValueError:
        return False

def main(filename):

    with open(filename,'r') as inputfile:
        lines=inputfile.readlines()

    if(len(lines) < 19):
        check_flag=1
        return(check_flag)

    integer_index_list=[2,4]
    float_index_list=list(range(6,10))+list(range(11,17))

    for ii in integer_index_list:
        check_int=is_integer(lines[ii])
        if not check_int:
            check_flag=1; return(check_flag)
        if int(lines[ii]) <= 0:
            check_flag=1; return(check_flag)
    
    if any(string not in ('mobility_steady_state','mobility_diffusivity','mobility_3d','ll','ipr') for string in lines[3].strip().split()):
        check_flag=1; return(check_flag)
    if lines[5].strip() not in ('obc','pbc'):
        check_flag=1; return(check_flag)
    if lines[10].strip() not in ('marcus','jortner','m-a','generalized'):
        check_flag=1; return(check_flag)
    if lines[17].strip() not in ('h','e'):
        check_flag=1; return(check_flag)

    for ii in float_index_list:
        check_float=is_float(lines[ii])
        if not check_float:
            check_flag=1; return(check_flag)

    for ii in range(2,len(float_index_list)):
        if np.sign(float(lines[float_index_list[ii]])) == -1:
            check_flag=1; return(check_flag)

    if check_optional(lines, lines[3].strip().split()) != 0:
        check_flag=1; return(check_flag)

    check_flag=0
    return(check_flag)

