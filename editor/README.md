# GOAT options editor

Editor for the input files of GOAT: `GOAToptions.dat`, read by `goat.exe`, and `SOoptions.dat`, read by `shapeopt.exe`. For every switch it shows a tooltip with the description, type and default value. It highlights the keys that GOAT reads, repeats and ignores. The Add menu inserts switches with their default values.

The same editor is the `GOAToptions` actor of SOLPS-GUI (`src/actors/GOAToptions.py`), where it also has a Qt Designer plugin.

## Requirements
- Python 3.8 or newer
- PySide6 (6.2 or newer), e.g. `pip install PySide6`, or the Python of a SMITER/SALOME installation

## Usage
```
python3 editor/GOAToptions.py [path/to/GOAToptions.dat | path/to/SOoptions.dat]
```
Without an argument, the editor opens `GOAToptions.dat` in the current directory.

The switches of a file are chosen by its name:
- `SOoptions*.dat` gets the switches of shapeopt, which always reads `./SOoptions.dat`.
- Any other file gets the switches of goat.

If the file does not exist yet, press F2 to fill it with:
- the stencil `<file>.stencil`, or `../baserun/<file>` if that exists;
- otherwise the default values of all switches, grouped by section.

The standalone editor saves a modified file when its window is closed. If the file cannot be saved, a warning is shown and the window stays open. Files are saved in the encoding they were read with: UTF-8, or Latin-1 if they are not valid UTF-8. New files are UTF-8, and the defaults are plain ASCII.

| Key | Action |
|---|---|
| F2 | Fill an empty file with the stencil or the defaults |
| F5 | Refresh the highlighting |
| Ctrl+S | Save |
| Ctrl+O | Open another options file |

The toolbar has the Add menu, Open, Reload, Save and Defaults. Defaults replaces the text with the default values of all switches. When you choose a switch from the Add menu, it is inserted before the current line. If the switch is already in the file, the cursor moves to its value instead.

### Highlighting
| Colour | Meaning |
|---|---|
| dark blue | switch of the file |
| green | repeated switch, the first one, used by GOAT |
| red | repeated switch, ignored by GOAT |
| orange | key that is not read from this file: an option of the old MATLAB version, a misspelled switch or a switch of the other file |
| dark green | comment |

Hover over a key or a value to see its tooltip. For an orange key, the tooltip suggests similar switches, e.g. for a wrong upper/lower case. For a switch of the other file, it shows that switch's tooltip. The status line counts the switches, the keys that are not read and the ignored repeats.

## How GOAT reads an options file
`mod_inputfileparser.F90` reads each line as
```
'key'                               'value'     # comment
```
- the key is between the first two single quotes, the value between the last two;
- keys are case-sensitive;
- `#` starts a comment anywhere on the line;
- only the first occurrence of a key is used;
- lines without four quotes, such as the `VERSION` line, are ignored;
- numbers in arrays are separated by commas.

The editor highlights by the same rules.

## Switches
The tooltips are in `goat_tooltips.py`, created from:

| Source | Switches | File |
|---|---|---|
| `Documentation/switches.tex` (bugfix-main branch) | 288: `goat.*`, `gg.*`, `ga.*` and `gd.main.*` | `GOAToptions.dat` |
| `src/Modules/GD/gdmod_userinput.F90`, `src/Optimization/optmod_numerics.F90`, `src/General/mod_linearsolverinterface.F90` | 146 grid deformation switches: `gd.design.*`, `gd.opt.num.*` and `gd.opt.ls.*` | `GOAToptions.dat` |
| `src/Modules/ShapeOpt/somod_userinput.F90` and the same numerics and linear solver | 110: `so.*`, `so.opt.num.*` and `so.opt.ls.*` | `SOoptions.dat` |

The switches of the sources are not documented in `switches.tex`, so their tooltips say so and name the routine that reads them:
- the type comes from the `ExtractOptionValue<Kind>` call;
- the default from the `SetDefault...` routine of the options type or its parent types;
- the description from the comments of the options type.

Where the comments are missing or describe another option, `goat_source_switches.py` has descriptions taken from other comments or from the code that uses the option.

### Regenerating the tooltips
After switches are added or changed in `switches.tex` or in the sources, run in this directory:
```
make SWITCHES=../Documentation/switches.tex SRC=../src
```
`SWITCHES` defaults to `../Documentation/switches.tex`, which only exists on the bugfix-main branch. On other branches, set it to the file of a bugfix-main checkout. Copy the new `goat_tooltips.py` also to SOLPS-GUI `src/actors`. The generator copies in SOLPS-GUI are in `src/translate`.

### Issues in the sources shown in the tooltips
- `goat.GDinputfilepath` is read but not used: grid deformation reads its switches from the main options file.
- Shapeopt reads the desired distance `d` of the vessel distance constraints from `so.ec.par.vdlb.d`, not from `so.ec.par.vd.d`. The upper and lower bound constraints both read `so.inec.par.vdlb.d`, so `so.inec.par.vdub.d` is never read.
- `so.inec.par.vad.alpha` and the angle bounds are given in degrees and converted to radians when read. The default of `alpha` is already in radians and is converted again if the switch is missing from `SOoptions.dat`, so set it in the file.

## Files
| File | Content |
|---|---|
| `GOAToptions.py` | the editor: the `GOAToptions` widget and the standalone program |
| `goat_tooltips.py` | tooltips of the switches, `tooltips` for `GOAToptions.dat` and `so_tooltips` for `SOoptions.dat` (generated, do not edit) |
| `create_goat_tooltips.py` | creates `goat_tooltips.py` from `switches.tex` and, with the `src` directory, from the sources |
| `goat_source_switches.py` | finds the switches in the Fortran sources; `python3 goat_source_switches.py ../src [SOoptions.dat]` lists them |
| `Makefile` | regenerates `goat_tooltips.py` |
