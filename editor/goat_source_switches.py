#!/usr/bin/env python3
"""Switches that the GOAT sources read, but that are not documented in
Documentation/switches.tex: the grid deformation (GD) options of
GOAToptions.dat with the optimization numerics and linear solver, and the
options of SOoptions.dat of the shapeopt program. Used by
create_goat_tooltips.py when the goat/src directory is given.

For every key read by ``call ExtractOptionValue<Kind>(fid, field, x%var)``

- the type follows from <Kind>,
- the default is the assignment ``x%var = value`` in the SetDefault routine
  of the type of x or of its parent types,
- the description is the ``! - var: text`` entry of the comments of the
  type (or its parents), the inline comment of the declaration of var or
  else the entry of the same variable in another type of the file.

Usage for a check::

    python3 goat_source_switches.py goat/src [SOoptions.dat]
"""

import math
import os
import re
import sys

# Sources read for each options file with the key prefix of the reads of
# x%fieldprefix // 'key': the optimization engines have the input file
# prefix 'gd.' (gdmod_optimizationengine.F90) or 'so.' (ShapeOptDriver.F90)
# and their linear solver has prefix // 'opt.'
# (optmod_optimizationengine.F90). shapeopt always reads ./SOoptions.dat
# (Runfiles/ShapeOptimization.F90).
SOURCES = {
    'GOAToptions.dat': [
        ('Modules/GD/gdmod_userinput.F90', ''),
        ('Optimization/optmod_numerics.F90', 'gd.'),
        ('General/mod_linearsolverinterface.F90', 'gd.opt.'),
    ],
    'SOoptions.dat': [
        ('Modules/ShapeOpt/somod_userinput.F90', ''),
        ('Optimization/optmod_numerics.F90', 'so.'),
        ('General/mod_linearsolverinterface.F90', 'so.opt.'),
    ],
}

# Group (submenu) of the switches of each read routine of GOAToptions.dat
GD_GROUPS = {
    'ReadRunfileOptions': '',
    'ReadDesignOptions': 'Design',
    'ReadDesignVariableOptions': 'Design',
    'ReadCostFunctionOptions': 'Cost function',
    'ReadCostFunctionOptionsLR': 'Cost function: length ratio (LR)',
    'ReadCostFunctionOptionsLRrad':
        'Cost function: radial length ratio (LRrad)',
    'ReadCostFunctionOptionsFAD':
        'Cost function: face angle difference (FAD)',
    'ReadCostFunctionOptionsFA': 'Cost function: face angle (FA)',
    'ReadCostFunctionOptionsCA': 'Cost function: cell angle (CA)',
    'ReadCostFunctionOptionsLD': 'Cost function: length distribution (LD)',
    'ReadCostFunctionOptionsPRPB':
        'Cost function: psi ratio, psi based (PRPB)',
    'ReadCostFunctionOptionsRT': 'Cost function: regularization term (RT)',
    'ReadConstraintOptions': 'Constraints',
    'ReadBoundaryFunctionConOptions': 'Constraint: boundary functions',
    'ReadFluxFunctionConOptions': 'Constraint: flux function',
    'ReadXPointConOptions': 'Constraint: X-points',
    'ReadOrthogonalityConOptions': 'Constraint: orthogonality',
    'ReadEdgelengthsConOptions': 'Constraint: edge lengths',
    'ReadFixedFluxvaluesConOptions': 'Constraint: fixed flux values',
    'ReadLinefoldingConOptions': 'Constraint: line folding',
    'ReadNumOptions': 'Optimization numerics',
    'ReadNumKKTOptions': 'Optimization numerics',
    'ReadNumLSOptions': 'Optimization: line search',
    'ReadNumNCPOptions': 'Optimization: NCP function',
    'ReadDLinearSolverOptions': 'Optimization: linear solver',
}

# (Section, group) of the switches of each read routine of SOoptions.dat
SO_GENERAL = 'SO \u2013 General'
SO_COST = 'SO \u2013 Cost function'
SO_CONSTRAINTS = 'SO \u2013 Constraints'
SO_OPTIMIZATION = 'SO \u2013 Optimization'
SO_GROUPS = {
    'ReadShapeOptimizationOptions': (SO_GENERAL, ''),
    'ReadDesignVariableOptionsSO': (SO_GENERAL, ''),
    'ReadCostfunctionOptionsSO': (SO_COST, ''),
    'ReadCostFunctionOptionsPLF':
        (SO_COST, 'Polygon levelset function (PLF)'),
    'ReadCostFunctionOptionsSOFA': (SO_COST, 'Face angle (FA)'),
    'ReadHessianApproximationOptionsSO': (SO_COST, 'Hessian approximation'),
    'ReadConstraintOptionsSO': (SO_CONSTRAINTS, ''),
    'ReadFixedVesselPointsConOptions':
        (SO_CONSTRAINTS, 'Fixed vessel points'),
    'ReadFixedVesselFluxConOptions': (SO_CONSTRAINTS, 'Fixed vessel flux'),
    'ReadVesselDistanceConOptions': (SO_CONSTRAINTS, 'Vessel distance'),
    'ReadVesselUpperBoundConOptions':
        (SO_CONSTRAINTS, 'Vessel distance upper bound'),
    'ReadVesselLowerBoundConOptions':
        (SO_CONSTRAINTS, 'Vessel distance lower bound'),
    'ReadVesselAngleDifferenceConOptions':
        (SO_CONSTRAINTS, 'Vessel angle difference'),
    'ReadNumOptions': (SO_OPTIMIZATION, 'Numerics'),
    'ReadNumKKTOptions': (SO_OPTIMIZATION, 'Numerics'),
    'ReadNumLSOptions': (SO_OPTIMIZATION, 'Line search'),
    'ReadNumNCPOptions': (SO_OPTIMIZATION, 'NCP function'),
    'ReadDLinearSolverOptions': (SO_OPTIMIZATION, 'Linear solver'),
}

GROUPS = {'GOAToptions.dat': GD_GROUPS, 'SOoptions.dat': SO_GROUPS}

# Values and groups where the defaults or the reading routine do not fit
VALUES = {
    'so.inec.par.vad.alpha': ('5', '<tt>5</tt> degrees'),
}
SWITCH_GROUPS = {
    'so.inec.par.vdlb.d': (SO_CONSTRAINTS, 'Vessel distance lower bound'),
}

# Descriptions where the comment entry of the variable is missing or is of
# another variable, taken from the comments of the type or from the code
# that uses the option (file:line of goat/src).
DESCRIPTIONS = {
    'gd.design.ec.orthogonality': 'Impose orthogonality constraints if 1 '
        '(per type of constraint, a field to indicate if the constraint '
        'should be imposed).',
    'gd.design.ec.fixedfluxvalues': 'Impose fixed flux value constraints if '
        '1 (per type of constraint, a field to indicate if the constraint '
        'should be imposed).',
    'gd.design.ec.writedata': 'Write out constraint data if 1 '
        '(gdmod_constraints.F90).',
    'gd.design.writedata': 'Write out design data if 1 '
        '(gdmod_optimizationengine.F90).',
    'gd.design.ec.par.xpoints.meth': "Can be 'loc' or 'grad'. If set to "
        "'loc', the X-point(s) will be constrained to their initial "
        "coordinates. If set to 'grad', gradient = 0 constraints are "
        'imposed and the X-point can move.',
    'gd.design.ec.par.fluxfunction.tangencypointtreatment': 'Treatment of '
        "tangency points: 'tangencypoint' imposes tangency point "
        "constraints, 'align' or 'noconstraint' (gdmod_constraints.F90).",
    'gd.design.ec.par.fluxfunction.fixallvesselvertices': 'Fix all target '
        'and vessel boundary vertices if 1 (gdmod_constraints.F90).',
    'gd.design.ec.par.edgelengths.usegoatdata': 'Constrain the lengths of '
        'the boundary layer edges of a grid generated by GOAT, if the grid '
        'has the GOAT grid generation data (gdmod_constraints.F90).',
    'gd.design.ec.par.edgelengths.useoriginallength': 'Keep the current '
        'lengths of the GOAT boundary layer edges. If 0, the lengths of '
        'edgedistgoat are imposed (gdmod_constraints.F90).',
    'gd.design.ec.par.edgelengths.edgedistgoat': 'Lengths of the GOAT '
        'boundary layer edges per boundary layer index if useoriginallength '
        'is 0. Edges of larger indices are not constrained '
        '(gdmod_constraints.F90).',
    'gd.design.ec.par.fixedfluxvalues.fixouterflux': 'Fix flux value of '
        'the outer boundary flux surface, similar to fixcoreflux.',
    'gd.design.ec.par.fixedfluxvalues.fixouterfluxmeth': "Method to fix "
        "the outer flux (either 'auto' or 'manual'), similar to "
        'fixcorefluxmeth.',
    'gd.design.ec.par.fixedfluxvalues.outerfluxval': 'Value(s) at which to '
        "fix the outer flux value in the case of the 'manual' method, "
        'similar to corefluxval.',
    'gd.design.inec.par.linefolding.smallnumber': 'Tolerance of the line '
        'folding constraints (gdmod_constraints.F90).',
    'gd.design.cfv.par.LD.weight.valinf': 'Weight very far away from the '
        'faces and points.',
    'gd.design.cfv.par.LD.weight.points.x': 'x coordinates of additional '
        'points of the weight distribution, with their decay length (d) '
        'and value (val).',
    'gd.design.cfv.par.LD.weight.points.y': 'y coordinates of additional '
        'points of the weight distribution.',
    'gd.design.cfv.par.LD.weight.points.d': 'Decay lengths of the '
        'additional points of the weight distribution.',
    'gd.design.cfv.par.LD.weight.points.val': 'Weights at the additional '
        'points of the weight distribution.',
    'gd.design.cfv.par.PRPB.weightatsep': 'Weight at the separatrix '
        '(X-point vertices).',
    'gd.design.cfv.par.PRPB.weightatinf': 'Weight far away from the '
        'separatrix.',
    'gd.design.cfv.par.PRPB.weightdecaylength': 'Decay length of the '
        'weight from the separatrix to the far value.',
    'gd.design.cfv.par.PRPB.biasatsep': 'Desired bias at the separatrix '
        '(X-point vertices).',
    'gd.design.cfv.par.PRPB.biasatinf': 'Desired bias far away from the '
        'separatrix.',
    'gd.design.cfv.par.PRPB.biasdecaylength': 'Decay length of the desired '
        'bias from the separatrix to the far value.',
    # SOoptions.dat (somod_userinput.F90)
    'so.remesh.itmax': 'Maximal number of remeshing steps that are '
        'allowed.',
    'so.ec.fixedvesselpoints': 'Impose the fixed vessel points constraints '
        'if 1.',
    'so.ec.fixedvesselflux': 'Impose the fixed vessel flux constraints if '
        '1.',
    'so.ec.goat': 'Impose the GOAT grid deformation constraints if 1. '
        'Their options are read separately (gd. switches of the GOAT '
        'options file).',
    'so.inec.vesselupperbound': 'Impose the vessel distance upper bound '
        'constraints if 1.',
    'so.inec.vessellowerbound': 'Impose the vessel distance lower bound '
        'constraints if 1.',
    'so.inec.vesselangledifference': 'Impose the vessel angle difference '
        'constraints if 1.',
    'so.ec.par.vdlb.d': 'Desired distance from the polygon of the vessel '
        'distance constraints. Note: the source reads this key, not '
        'so.ec.par.vd.d (somod_userinput.F90).',
    'so.inec.par.vdlb.d': 'Desired distance from the polygon of the vessel '
        'distance lower bound and also of the upper bound constraints. '
        'Note: the source reads this key for both bounds, the upper bound '
        'does not read so.inec.par.vdub.d (somod_userinput.F90).',
    'so.inec.par.vad.dthetav': 'Same as dthetas, but vertID based (should '
        'have the same size). In degrees.',
    'so.inec.par.vad.dthetas': 'Bound for angle deviation (structure '
        'based). In degrees, converted to radians when read.',
    'so.inec.par.vad.alpha': 'Minimal angle (scalar, one value). In '
        'degrees, converted to radians when read. Set it in the file: '
        'without it, the default (already in radians) is converted again '
        '(somod_userinput.F90).',
    'so.cfv.type': "Cost function type: 'PLF' (polygon levelset function), "
        "'SOFA' (face angle), 'general' or 'no'.",
    'so.cfv.dogoatreduction': 'Make a reduced cost function by solving the '
        'GOAT equations for each cost function evaluation.',
    'so.cfv.includesolps': 'Include a SOLPS contribution. Requires also the '
        'GOAT reduction (dogoatreduction) to be active.',
    'so.cfv.par.FA.vertIDs': 'IDs of the vertices where to impose the cost '
        'function (note: at least three subsequent IDs have to be present '
        'to have a cost function contribution).',
    '*.opt.num.ncp.ncpfun': 'Nonlinear complementarity problem function: '
        "'max', 'FB' (Fisher-Burmeister) or 'FBsmooth'.",
    '*.opt.num.ncp.alpha': "Numerical parameter of the 'max' and "
        "'FBsmooth' NCP functions.",
}

# Words at the end of a comment line that continue on the next line
CONTINUED = {'a', 'an', 'and', 'as', 'at', 'be', 'by', 'for', 'from', 'in',
             'is', 'of', 'on', 'or', 'the', 'to', 'with'}

TYPES = {
    'integer0d': 'integer',
    'logical0d': 'integer (0 or 1)',
    'real0d': 'real',
    'integer1d': 'integer array',
    'real1d': 'real array',
    'integer2d': 'integer matrix',
    'real2d': 'real matrix',
    'character': 'string',
}

TYPE_START = re.compile(r'^\s*type\s*(,[^:]*)?::\s*(\w+)\s*$', re.I)
TYPE_END = re.compile(r'^\s*end\s*type\b', re.I)
EXTENDS = re.compile(r'extends\s*\(\s*(\w+)\s*\)', re.I)
ROUTINE_START = re.compile(
    r'^\s*(?:recursive\s+)?subroutine\s+(\w+)\s*\(\s*(\w+)', re.I)
ROUTINE_END = re.compile(r'^\s*end\s+subroutine\b', re.I)
DECLARATION = re.compile(r'^\s*[\w(), :*=]+?::\s*(.+)$')
EXTRACT = re.compile(r'call\s+ExtractOptionValue(\w+)\s*\(\s*\w+\s*,\s*(\w+)'
                     r'\s*,\s*\w+%(\w+)\s*\)', re.I)


def split_comment(line):
    """Returns the code and the comment of a Fortran line."""
    quote = None
    for i, c in enumerate(line):
        if quote:
            if c == quote:
                quote = None
        elif c in '\'"':
            quote = c
        elif c == '!':
            return line[:i], line[i + 1:]
    return line, None


def logical_lines(path):
    """Yields (code, comment) with continued code lines (&) joined."""
    code_parts, comments = [], []
    for raw in open(path, errors='replace'):
        code, comment = split_comment(raw.rstrip('\n'))
        if code_parts:
            code = code.lstrip().lstrip('&')
        if code.rstrip().endswith('&'):
            code_parts.append(code.rstrip()[:-1])
            if comment is not None:
                comments.append(comment)
            continue
        code = ''.join(code_parts) + code
        code_parts = []
        if comment is not None:
            comments.append(comment)
        if len(comments) == 1:  # Keep the indentation of comment lines
            yield code, comments[0].rstrip()
        else:
            yield code, ' '.join(c.strip() for c in comments) \
                if comments else None
        comments = []


def parse_file(path):
    """Returns the types and routines of a Fortran file."""
    types, routines = {}, {}
    current_type = routine = None
    for code, comment in logical_lines(path):
        if current_type is None and routine is None:
            m = TYPE_START.match(code)
            if m:
                parent = EXTENDS.search(m.group(1) or '')
                current_type = {'name': m.group(2),
                                'parent': parent.group(1).lower()
                                if parent else None,
                                'comments': [], 'inline': {}}
                types[m.group(2).lower()] = current_type
                continue
        if current_type is not None:
            if TYPE_END.match(code):
                current_type = None
            elif not code.strip():
                current_type['comments'].append(comment)  # None: blank
            else:
                m = DECLARATION.match(code)
                if m and comment and 'procedure' not in code.lower():
                    for var in re.findall(r'(\w+)\s*(?:\([^)]*\))?\s*(?:,|$)',
                                          m.group(1)):
                        current_type['inline'][var.lower()] = comment
            continue
        m = ROUTINE_START.match(code)
        if m:
            routine = {'name': m.group(1), 'dummy': m.group(2).lower(),
                       'type': None, 'assign': {}, 'empty': set(),
                       'reads': [], 'field': None}
            routines[m.group(1).lower()] = routine
            continue
        if routine is None:
            continue
        if ROUTINE_END.match(code):
            routine = None
            continue
        dummy = routine['dummy']
        m = re.match(r'^\s*(?:class|type)\s*\(\s*(\w+)\s*\)[^:]*::\s*'
                     + dummy + r'\b', code, re.I)
        if m:
            routine['type'] = m.group(1).lower()
            continue
        m = re.match(r'^\s*' + dummy + r'%(\w+)\s*=\s*(.+?)\s*$', code, re.I)
        if m:
            routine['assign'][m.group(1).lower()] = m.group(2)
        for var in re.findall(dummy + r'%(\w+)\s*\(\s*0\s*\)',
                              code if 'allocate' in code.lower() else '',
                              re.I):
            routine['empty'].add(var.lower())
        m = re.match(r'^\s*field\s*=\s*(.+?)\s*$', code, re.I)
        if m:
            routine['field'] = m.group(1)
        m = EXTRACT.search(code)
        if m:
            kind, argument, var = m.groups()
            expression = routine['field'] if argument.lower() == 'field' \
                else argument
            routine['reads'].append((expression, kind.lower(), var.lower()))
    return types, routines


def chain(types, name):
    """The type and its parent types."""
    while name in types:
        yield name
        name = types[name]['parent']


def entry_names(text):
    """Names of a comment entry, e.g. 'includebox(x, y)' gives
    includeboxx and includeboxy.
    """
    m = re.fullmatch(r'(\w+)\(([\w, ]+)\)', text.strip())
    if m:
        return [m.group(1).lower() + n.strip().lower()
                for n in m.group(2).split(',')]
    return [n.strip().lower() for n in text.split(',')]


def comment_entries(lines):
    """Returns [(names, text)] of the '- name: text' or '- name   text'
    comment entries with their continuation lines.
    """
    entries, current, dash, dashless = [], None, 0, False
    for line in lines:
        if line is None or not line.strip():
            current = None
            continue
        text = line.strip()
        indent = len(line) - len(line.lstrip())
        m = re.match(r'(-\s*)?(\w+\([\w, ]+\)|[\w<>]+(?:\s*,\s*[\w<>]+)*)'
                     r'\s*,?\s*(?::|\s{2,})\s*(.*)$', text)
        if m and (m.group(1) or indent <= 4):
            dashless = not m.group(1)
            m = (None, m.group(2), m.group(3))
            m = type('Match', (), {'group': lambda self, i, m=m: m[i]})()
            current = (entry_names(m.group(1)), [m.group(2)])
            entries.append(current)
            dash = len(line) - len(line.lstrip())
            continue
        indented = indent > dash
        if current is not None and dashless and indent <= 4 \
           and re.fullmatch(r'[\w<>]+(\s*,\s*[\w<>]+)*\s*,?', text):
            current[0].extend(entry_names(text.rstrip(',')))  # More names
            continue
        if current is None or (text.endswith(':') and not indented):
            current = None
            continue
        if text.startswith('-'):  # '- ' continuing an unfinished sentence
            if current[1][-1].rstrip().endswith('.'):
                current = None
            else:
                current[1].append(text[1:].strip())
            continue
        first = text.split()[0]
        previous = current[1][-1].split()[-1].lower() if current[1][-1] \
            else ''
        if indented or not text[0].isupper() or first.isupper() \
           or previous in CONTINUED:
            current[1].append(text)
        else:
            current = None
    return [(names, ' '.join(t for t in text if t)) for names, text
            in entries]


def matches(names, var):
    for name in names:
        pattern = re.escape(name).replace(re.escape('<x>'), r'\w*')
        if re.fullmatch(pattern, var):
            return True
    return False


def description(types, type_name, var):
    for name in chain(types, type_name):
        for names, text in comment_entries(types[name]['comments']):
            if matches(names, var) and text:
                return text
    for name in chain(types, type_name):
        if var in types[name]['inline']:
            return types[name]['inline'][var]
    for t in types.values():  # Same variable in a type of the same family
        if len(os.path.commonprefix([t['name'].lower(), type_name])) < 12:
            continue
        for names, text in comment_entries(t['comments']):
            if matches(names, var) and text:
                return text
        if var in t['inline']:
            return t['inline'][var]
    return ''


def default(types, routines, type_name, var):
    """Returns the Fortran expression of the default of var or None."""
    for name in chain(types, type_name):
        for routine in routines.values():
            if routine['type'] == name \
               and routine['name'].lower().startswith('setdefault'):
                if var in routine['assign']:
                    return routine['assign'][var]
                if var in routine['empty']:
                    return '[]'
    return None


def fortran_value(expression, switch_type):
    """Converts a Fortran default to the value of the options file."""
    if expression is None:
        return '[]' if 'array' in switch_type or 'matrix' in switch_type \
            else ''
    value = expression.strip()
    if value.lower() in ('.true.', '.false.'):
        return '1' if value.lower() == '.true.' else '0'
    if re.fullmatch(r"'[^']*'|\"[^\"]*\"", value):
        return value[1:-1]
    value = re.sub(r'(\d|\.)_\w+', r'\1', value)  # kind, e.g. 1e-5_R8
    value = re.sub(r'\bpi\w*', 'pi', value, flags=re.I)
    value = value.replace('(/', '[').replace('/)', ']')
    if re.fullmatch(r'[-+0-9.eEdD]+', value):
        number = float(value.lower().replace('d', 'e'))
        return '0' if number == 0 else value
    if re.fullmatch(r'[-+0-9.eE*/ ()pi]+', value):
        return '%.10g' % eval(value, {'__builtins__': {}}, {'pi': math.pi})
    return value


def escape(text):
    return text.replace('&', '&amp;').replace('<', '&lt;') \
               .replace('>', '&gt;')


def source_switches(src, documented, section='Grid Deformation (GD)',
                    options_file='GOAToptions.dat'):
    """Returns [(name, section, group, type, default, value, description)]
    of the switches of options_file read in the sources src of GOAT, that
    are not in the documented switches.
    """
    switches, seen = [], set(documented)
    for path, prefix in SOURCES[options_file]:
        types, routines = parse_file(os.path.join(src, path))
        for routine in routines.values():
            for expression, kind, var in routine['reads']:
                literal = re.search(r"'([^']*)'\s*$", expression or '')
                if not literal:
                    continue
                key = literal.group(1)
                if not re.fullmatch(r"\s*'[^']*'\s*", expression):
                    key = prefix + key  # x%fieldprefix // 'key'
                if key in seen:
                    continue
                seen.add(key)
                switch_type = TYPES.get(kind, kind)
                expression = default(types, routines, routine['type'], var)
                value = fortran_value(expression, switch_type)
                default_html = '<tt>' + escape(value) + '</tt>' \
                    if value else 'not set by defaults'
                if value == '[]':
                    default_html = 'empty'
                value, default_html = VALUES.get(key, (value, default_html))
                text = DESCRIPTIONS.get(key) \
                    or DESCRIPTIONS.get('*' + key[key.index('.'):]) \
                    or description(types, routine['type'], var)
                weight = key.replace('.LD.length.', '.LD.weight.')
                if weight != key and key not in DESCRIPTIONS:
                    text = DESCRIPTIONS.get(weight) or next(
                        (s[6].split('\n')[0] for s in switches
                         if s[0] == weight), '')
                    text = re.sub(r'\b([Ww])eight(s?)\b', lambda m:
                                  ('D' if m.group(1) == 'W' else 'd')
                                  + 'esired length' + m.group(2), text)
                    text = text.replace('desired desired', 'desired')
                text = text.strip()
                text = escape(text[0].upper() + text[1:]) if text \
                    else 'No description in the GOAT source.'
                if not text.endswith(('.', '?', ')')):
                    text += '.'
                text += ('\n<i>Not in switches.tex; read by %s (%s) into '
                         '%s.</i>' % (routine['name'], os.path.basename(path),
                                      var))
                group = GROUPS[options_file].get(routine['name'],
                                                 routine['name'])
                switch_section, group = SWITCH_GROUPS.get(key, group) \
                    if isinstance(group, tuple) else (section, group)
                switches.append((key, switch_section, group, switch_type,
                                 default_html, value, text))
    return switches


if __name__ == '__main__':
    options_file = sys.argv[2] if len(sys.argv) > 2 else 'GOAToptions.dat'
    for switch in source_switches(sys.argv[1], (), options_file=options_file):
        print('%s | %s | %s | %s | %s\n    %s' % (switch[0], switch[2],
              switch[3], switch[4], switch[5], switch[6]))
