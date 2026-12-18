#!/usr/bin/env python3
"""Creates the GOAT switch tooltips module goat_tooltips.py for the
GOAToptions.py editor from Documentation/switches.tex of GOAT, which lists
the switches as::

    \\section{...}  \\subsection*{...}  \\subsubsection*{...}
    \\sw{name}{type}{default}{description}

Usage::

    python3 create_goat_tooltips.py switches.tex [goat/src] \
        > goat_tooltips.py

With the goat/src directory, the switches of grid deformation (GD) that
GOAT reads from GOAToptions.dat, but that are not in switches.tex, are added
from the sources by goat_source_switches.py, as well as the so_tooltips of
SOoptions.dat of the shapeopt program.

Each switch gives an entry of the tooltips dictionary::

    'name' : (section, group, type, default, value, description)

where group is the subsection (or subsubsection) of the switch, default and
description are HTML for the tooltip, and value is the default value as
plain text to be inserted into the options file. Switches keep the order of
switches.tex that is used for the Add menu and the defaults template.
"""

import math
import re
import sys

# LaTeX commands with one argument and the HTML they are converted to
FORMAT_COMMANDS = {
    'texttt': ('<tt>', '</tt>'),
    'textbf': ('<b>', '</b>'),
    'textit': ('<i>', '</i>'),
    'emph': ('<i>', '</i>'),
}

# LaTeX symbols in math mode
MATH_SYMBOLS = {
    r'\cdot': '\u00b7',
    r'\pi': '\u03c0',
}


def strip_comments(tex):
    """Removes % comments up to the end of the line, but not escaped \\%."""
    return '\n'.join(re.sub(r'(?<!\\)%.*', '', line)
                     for line in tex.splitlines())


def group_argument(tex, start):
    """Returns the content of the balanced {} group starting at index start
    (skipping leading whitespace) and the index after the closing brace.
    """
    while tex[start].isspace():
        start += 1
    if tex[start] != '{':
        raise ValueError('Expected { at: ' + tex[start:start + 40])
    depth = 0
    for i in range(start, len(tex)):
        if tex[i] == '\\':  # Escaped brace \{ or \} does not count
            continue
        if tex[i] == '{' and tex[i - 1] != '\\':
            depth += 1
        elif tex[i] == '}' and tex[i - 1] != '\\':
            depth -= 1
            if depth == 0:
                return tex[start + 1:i], i + 1
    raise ValueError('Unbalanced braces at: ' + tex[start:start + 40])


def math_to_html(text):
    for symbol, html in MATH_SYMBOLS.items():
        text = text.replace(symbol, html)
    text = text.replace('\\', '')
    # Single letters, e.g. $i$, are variables
    return re.sub(r'\b([A-Za-z])\b', r'<i>\1</i>', text)


def to_html(tex):
    """Converts the LaTeX of switches.tex to HTML for the tooltips."""
    text = tex.replace('&', '&amp;').replace('<', '&lt;').replace('>', '&gt;')
    # Math mode
    text = re.sub(r'\$([^$]*)\$', lambda m: math_to_html(m.group(1)), text)
    # Formatting commands, innermost first
    pattern = re.compile(r'\\(' + '|'.join(FORMAT_COMMANDS) + r')\{([^{}]*)\}')
    while True:
        text, n = pattern.subn(lambda m: FORMAT_COMMANDS[m.group(1)][0]
                               + m.group(2) + FORMAT_COMMANDS[m.group(1)][1],
                               text)
        if n == 0:
            break
    text = text.replace(r'\dots', '\u2026').replace(r'\ ', ' ')
    text = text.replace(r'\_', '_').replace(r'\%', '%')
    text = text.replace('--', '\u2013')
    # Quotes `x' -> 'x'
    text = re.sub(r"`", "'", text)
    text = text.replace('{', '').replace('}', '')
    text = re.sub(r'[ \t]+', ' ', text)
    return '\n'.join(line.strip() for line in text.strip().splitlines())


def to_text(html):
    """Plain text of the HTML."""
    text = re.sub(r'<[^>]*>', '', html)
    return text.replace('&lt;', '<').replace('&gt;', '>').replace('&amp;', '&')


def default_value(switch_type, default_tex):
    """Returns the default as a plain value to put between the quotes of
    the options file, e.g. GG, 0, 1e-3, [1, 2] or [] for empty arrays.
    """
    match = re.search(r'\\texttt\{((?:[^{}]|\{[^{}]*\})*)\}', default_tex)
    if not match or default_tex.strip().startswith(('empty', 'not set')):
        if 'array' in switch_type:
            return '[]'
        if switch_type.startswith('integer (0 or 1)'):
            return '0'
        return ''
    value = match.group(1).replace(r'\_', '_')
    value = value.strip().strip("`'").strip()
    if '$' in value:  # Expression, e.g. 15$\cdot\pi/180$
        expression = value.replace('$', '').replace(r'\cdot', '*') \
                          .replace(r'\pi', 'pi')
        if re.fullmatch(r'[0-9.eE+\-*/ ()pi]+', expression):
            value = '%.10g' % eval(expression, {'__builtins__': {}},
                                   {'pi': math.pi})
    return value


def menu_title(heading):
    """Menu title of a heading without long explanations in parentheses."""
    title = re.sub(r'\s*\(([^()]*)\)',
                   lambda m: '' if len(m.group(1).split()) > 3 else m.group(0),
                   heading)
    return title.strip()


def parse(tex):
    """Returns the tooltips list of (name, section, group, type, default,
    value, description) in the order of switches.tex and the notes of the
    groups as {(section, group): note}.
    """
    tex = strip_comments(tex)
    body = tex[tex.index(r'\begin{document}'):tex.index(r'\end{document}')]
    token = re.compile(r'\\(section|subsection|subsubsection)\*?\s*\{'
                       r'|\\sw\s*\{|\\(?:paragraph)\{')
    switches = []
    notes = {}
    section = subsection = group = ''
    subsection_has_switches = False
    position = 0
    while True:
        match = token.search(body, position)
        if not match:
            break
        kind = match.group(1)
        if kind is None and match.group(0).startswith(r'\sw'):
            args = []
            position = match.end() - 1
            for _ in range(4):
                arg, position = group_argument(body, position)
                args.append(arg)
            name, switch_type, default, description = args
            name = name.replace(r'\_', '_')
            switch_type = to_text(to_html(switch_type))
            switches.append((name, section, group, switch_type,
                             to_html(default),
                             default_value(switch_type, default),
                             to_html(description)))
            if group == subsection:
                subsection_has_switches = True
            continue
        if kind is None:  # \paragraph{} ends the switches
            break
        heading, position = group_argument(body, match.end() - 1)
        heading = menu_title(to_text(to_html(heading)))
        if heading == 'Notes':  # Itemized notes before the first section
            position = body.index(r'\end{itemize}', position)
            continue
        if kind == 'section':
            section, subsection, group = heading, '', ''
        elif kind == 'subsection':
            subsection = group = heading
            subsection_has_switches = False
        else:  # subsubsection, e.g. "Topomesh: I/O" if Topomesh is empty
            if subsection and not subsection_has_switches:
                group = subsection + ': ' + heading
            else:
                group = heading
        # Text after the heading until the next command is a note
        next_command = token.search(body, position)
        note = body[position:next_command.start() if next_command else None]
        note = to_html(re.sub(r'\\newpage|\\vspace\{[^}]*\}', '', note))
        if note:
            notes[(section, group)] = note
    return switches, notes


def notes_items(tex):
    """The items of the Notes section as HTML."""
    match = re.search(r'\\section\*\{Notes\}\s*\\begin\{itemize\}(.*?)'
                      r'\\end\{itemize\}', strip_comments(tex), re.S)
    if not match:
        return []
    return [to_html(item) for item in match.group(1).split(r'\item')
            if item.strip()]


def write_switches(output, variable, switches, comment):
    quote = lambda s: repr(s)
    output.write('# %s\n%s = {\n' % (comment, variable))
    for name, section, group, switch_type, default, value, description \
            in switches:
        output.write('\n    %s: (%s, %s, %s,\n        %s, %s,\n'
                     '        """%s"""),\n'
                     % (quote(name), quote(section), quote(group),
                        quote(switch_type), quote(default), quote(value),
                        description.replace('\\', '\\\\')
                                   .replace('"""', '\\"\\"\\"')))
    output.write('\n}\n')


def write_module(switches, notes, items, output, so_switches=()):
    quote = lambda s: repr(s)
    output.write('# -*- coding: utf-8 -*-\n')
    output.write('"""GOAT switch tooltips created by '
                 'create_goat_tooltips.py\nfrom GOAT '
                 'Documentation/switches.tex and the sources. Do not '
                 'edit.\n\n'
                 "tooltips['name'] = (section, group, type, default, value, "
                 'description)\n\nfor the switches of GOAToptions.dat and '
                 'so_tooltips for SOoptions.dat\nof shapeopt.\n"""\n\n')
    output.write('notes = [\n')
    for item in items:
        output.write('    %s,\n' % quote(item))
    output.write(']\n\n')
    output.write('group_notes = {\n')
    for (section, group), note in notes.items():
        output.write('    (%s, %s):\n        %s,\n'
                     % (quote(section), quote(group), quote(note)))
    output.write('}\n\n')
    write_switches(output, 'tooltips', switches,
                   'Switches of GOAToptions.dat read by goat')
    output.write('\n')
    write_switches(output, 'so_tooltips', so_switches,
                   'Switches of SOoptions.dat read by shapeopt')


def add_source_switches(switches, src):
    """Adds the switches read in the sources src of GOAT that are not
    documented after the documented ones of their section.
    """
    from goat_source_switches import source_switches
    documented = [s[0] for s in switches]
    gd_section = next((s[1] for s in switches if s[0].startswith('gd.')),
                      'Grid Deformation (GD)')
    added = source_switches(src, documented, gd_section)
    for switch in added:
        last = max((i for i, s in enumerate(switches) if s[1] == switch[1]),
                   default=len(switches) - 1)
        switches.insert(last + 1, switch)
    sys.stderr.write('%d switches from %s\n' % (len(added), src))
    return switches


def shapeopt_switches(src):
    """The switches of SOoptions.dat read by shapeopt from the sources."""
    from goat_source_switches import (source_switches, SO_GENERAL, SO_COST,
                                      SO_CONSTRAINTS, SO_OPTIMIZATION)
    order = [SO_GENERAL, SO_COST, SO_CONSTRAINTS, SO_OPTIMIZATION]
    switches = source_switches(src, (), options_file='SOoptions.dat')
    switches.sort(key=lambda s: order.index(s[1]) if s[1] in order
                  else len(order))
    sys.stderr.write('%d SOoptions.dat switches from %s\n'
                     % (len(switches), src))
    return switches


if __name__ == '__main__':
    if len(sys.argv) not in (2, 3):
        sys.exit('Usage: create_goat_tooltips.py switches.tex [goat/src] '
                 '> goat_tooltips.py')
    with open(sys.argv[1], encoding='utf-8') as f:
        tex = f.read()
    switches, notes = parse(tex)
    so_switches = []
    if len(sys.argv) == 3:
        add_source_switches(switches, sys.argv[2])
        so_switches = shapeopt_switches(sys.argv[2])
    names = [s[0] for s in switches]
    duplicates = sorted({n for n in names if names.count(n) > 1})
    if duplicates:
        sys.stderr.write('Duplicate switches: %s\n' % ', '.join(duplicates))
    write_module(switches, notes, notes_items(tex), sys.stdout, so_switches)
    sys.stderr.write('%d switches\n' % len(switches))
