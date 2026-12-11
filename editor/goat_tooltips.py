# -*- coding: utf-8 -*-
"""GOAT switch tooltips created by create_goat_tooltips.py
from GOAT Documentation/switches.tex and the sources. Do not edit.

tooltips['name'] = (section, group, type, default, value, description)

for the switches of GOAToptions.dat and so_tooltips for SOoptions.dat
of shapeopt.
"""

notes = [
    'Each switch is listed under the key as it appears in the options file (e.g. <tt>goat.debug</tt>). Keys are read by the read routines in the <tt>goatmod_userinput</tt> module.',
    'Types: <i>integer (0 or 1)</i> (<tt>1</tt>/<tt>0</tt>), <i>integer</i>, <i>real</i>, <i>string</i>, and the array variants (<i>integer array</i>, <i>real array</i>). Numbers provided in the arrays <b>must</b> be separated by a comma.',
    '"Empty" means a zero-length array.',
    'When SOLPS mode is active, the I/O file paths default to the <tt>solps_*</tt> paths of <tt>mod_global_environment</tt>. This is in principle available but it is not yet fully supported.',
    'Discaimer: the switches <tt>gg.ref.XXX</tt> are meant for poloidal refinement, while <tt>gg.radref.XXX</tt> are meant for radial refinement. Ideally speaking, <tt>gg.ref.XXX</tt> would be equilvalent to <tt>gg.polref.XXX</tt>.',
]

group_notes = {
    ('GOAT – Environment', 'Face label mappings'):
        'Those are only required when working with GD and GA.',
}

# Switches of GOAToptions.dat read by goat
tooltips = {

    'goat.debug': ('GOAT – General', 'General', 'integer (0 or 1)',
        '<tt>0</tt>', '0',
        """If set to <tt>1</tt> and the <tt>goat_debug</tt> execuatable is run, it provides extra screen output."""),

    'goat.meth': ('GOAT – General', 'General', 'string',
        "<tt>'GG'</tt>", 'GG',
        """GOAT running method. Currently, only <tt>'GG'</tt> (Grid Generation) is supported. Users can select <tt>'GD'</tt> for Grid Deformation or <tt>'GA'</tt> for Grid Adaptation, yet those are not fully mature/supported."""),

    'goat.readstate': ('GOAT – Environment', '', 'integer (0 or 1)',
        '<tt>0</tt>', '0',
        """Read the plasma state."""),

    'goat.readstatemeth': ('GOAT – Environment', '', 'string',
        "<tt>'b2fplasmf'</tt>", 'b2fplasmf',
        """Method to read the state; can be <tt>'b2fstate'</tt> or <tt>'b2fplasmf'</tt>."""),

    'goat.statefilepath': ('GOAT – Environment', '', 'string',
        "<tt>'./b2fplasmf'</tt> (SOLPS: <tt>solps_statefilepath</tt>)", './b2fplasmf',
        """State file to read."""),

    'goat.gridfilepath': ('GOAT – Environment', 'Input file names', 'string',
        "<tt>'./traduit.out.b2us'</tt> (SOLPS: <tt>solps_gridfilepath</tt>)", './traduit.out.b2us',
        """File path to the file with grid data (e.g. the <tt>traduit.out.b2us</tt> file)."""),

    'goat.structurefilepath': ('GOAT – Environment', 'Input file names', 'string',
        "<tt>'./structure.dat'</tt> (SOLPS: <tt>solps_structurefilepath</tt>)", './structure.dat',
        """The <tt>structure.dat</tt> file to read."""),

    'goat.magneticfieldfilepath': ('GOAT – Environment', 'Input file names', 'string',
        "<tt>'./rzpsi.dat'</tt> (SOLPS: <tt>solps_magneticfieldfilepath</tt>)", './rzpsi.dat',
        """Magnetic field file to read."""),

    'goat.GDinputfilepath': ('GOAT – Environment', 'Input file names', 'string',
        "<tt>'./GOAToptions.dat'</tt>", './GOAToptions.dat',
        """Path towards the file where the options for grid deformation are defined."""),

    'goat.writefilepath': ('GOAT – Environment', 'Output options', 'string',
        "<tt>'traduit.out.b2us'</tt> (SOLPS: <tt>solps_writefilepath</tt>)", 'traduit.out.b2us',
        """Path where the output traduit file is written."""),

    'goat.write_final': ('GOAT – Environment', 'Output options', 'integer (0 or 1)',
        '<tt>1</tt>', '1',
        """Write final output."""),

    'goat.write_traduitb2us': ('GOAT – Environment', 'Output options', 'integer (0 or 1)',
        '<tt>1</tt>', '1',
        """Write unstructured traduit file."""),

    'goat.write_b2agdat': ('GOAT – Environment', 'Output options', 'integer (0 or 1)',
        '<tt>1</tt>', '1',
        """Write final <tt>b2ag.dat</tt> file for use in b2ag."""),

    'goat.write_OMPdata': ('GOAT – Environment', 'Output options', 'integer (0 or 1)',
        '<tt>0</tt>', '0',
        """Write OMP data in the traduit file."""),

    'goat.write_topologicaldata': ('GOAT – Environment', 'Output options', 'integer (0 or 1)',
        '<tt>0</tt>', '0',
        """Write out X-, O-, and strike point information, and other topological data."""),

    'goat.vesselmode': ('GOAT – Environment', 'Case identification (TO BE CHECKED)', 'integer (0 or 1)',
        '<tt>0</tt>', '0',
        """Set to true if the case is a vessel mode grid."""),

    'goat.slab': ('GOAT – Environment', 'Case identification (TO BE CHECKED)', 'integer (0 or 1)',
        '<tt>0</tt>', '0',
        """True if slab grid."""),

    'goat.artificial_slab': ('GOAT – Environment', 'Case identification (TO BE CHECKED)', 'integer (0 or 1)',
        '<tt>0</tt>', '0',
        """True if artificial slab."""),

    'goat.facelabelmappingGG': ('GOAT – Environment', 'Face label mappings', 'integer array',
        'empty', '[]',
        """Labels as defined in the grid generator. Must have the same length as <tt>goat.facelabelmappingGA</tt>."""),

    'goat.facelabelmappingGD': ('GOAT – Environment', 'Face label mappings', 'integer array',
        'empty', '[]',
        """Corresponding labels for GD (the first GG label is mapped to the first GD label here)."""),

    'goat.facelabelmappingGA': ('GOAT – Environment', 'Face label mappings', 'integer array',
        'empty', '[]',
        """Corresponding labels for GA (the first GG label is mapped to the first GA label here)."""),

    'goat.facelabelsubfrom': ('GOAT – Environment', 'Face label mappings', 'integer array',
        'empty', '[]',
        """Substitution of this face label …"""),

    'goat.facelabelsubto': ('GOAT – Environment', 'Face label mappings', 'integer array',
        'empty', '[]',
        """… to this face label in the GA to GD interface."""),

    'goat.OMP_r': ('GOAT – Environment', 'OMP and IMP definition', 'real array (2)',
        '<tt>[0, 0]</tt>', '[0, 0]',
        """R coordinates that define the outer mid plane line segment."""),

    'goat.OMP_z': ('GOAT – Environment', 'OMP and IMP definition', 'real array (2)',
        '<tt>[0, 0]</tt>', '[0, 0]',
        """Z coordinates that define the outer mid plane line segment."""),

    'goat.IMP_r': ('GOAT – Environment', 'OMP and IMP definition', 'real array (2)',
        '<tt>[0, 0]</tt>', '[0, 0]',
        """R coordinates that define the inner mid plane line segment."""),

    'goat.IMP_z': ('GOAT – Environment', 'OMP and IMP definition', 'real array (2)',
        '<tt>[0, 0]</tt>', '[0, 0]',
        """Z coordinates that define the inner mid plane line segment."""),

    'goat.grid.type': ('GOAT – Grid', '', 'string',
        "<tt>'plasma'</tt>", 'plasma',
        """The type of grid that is considered. Only <tt>'plasma'</tt> is currently available."""),

    'goat.grid.readmeth': ('GOAT – Grid', '', 'string',
        "<tt>'b2fgmtry'</tt>", 'b2fgmtry',
        """The type of input file. Can be <tt>'b2fgmtry'</tt> or <tt>'traduitb2us'</tt>. Both are unstructured."""),

    'goat.mf.readmeth': ('GOAT – Magnetic Field', '', 'string',
        "<tt>'default'</tt>", 'default',
        """Method to read in the magnetic field data. Only <tt>'readrzpsi'</tt> and <tt>'default'</tt> are supported for now; both use the <tt>readrzpsi</tt> routine."""),

    'goat.mf.interpC': ('GOAT – Magnetic Field', '', 'integer',
        '<tt>3</tt>', '3',
        """Desired continuity of the interpolant."""),

    'goat.mf.interpM': ('GOAT – Magnetic Field', '', 'integer',
        '<tt>6</tt>', '6',
        """Order of the interpolant describing the values at the grid nodes."""),

    'goat.mf.interpmeth': ('GOAT – Magnetic Field', '', 'string',
        "<tt>'uniformgrid'</tt>", 'uniformgrid',
        """Interpolant method: <tt>'uniformgrid'</tt> for data given on a uniform grid, <tt>'centered'</tt> for default non-uniform grids."""),

    'goat.mf.reinterpolate': ('GOAT – Magnetic Field', '', 'integer (0 or 1)',
        '<tt>0</tt>', '0',
        """Reinterpolate the magnetic field for a different resolution defined by <tt>goat.mf.resx</tt> and <tt>goat.mf.resy</tt>."""),

    'goat.mf.resx': ('GOAT – Magnetic Field', '', 'integer',
        '<tt>100</tt>', '100',
        """Resolution in x-direction for reinterpolation."""),

    'goat.mf.resy': ('GOAT – Magnetic Field', '', 'integer',
        '<tt>100</tt>', '100',
        """Resolution in y-direction for reinterpolation."""),

    'goat.mf.RBtor': ('GOAT – Magnetic Field', '', 'real',
        '<tt>0</tt>', '0',
        """Product of toroidal magnetic field and major radius (assumed constant here) in [Tm]. Note: this value can be signed, the sign indicating positive or negative toroidal direction of the magnetic field.
The direction is not important for GOAT purposes, and it is completely related to the final application of the grid: e.g., for a SOLPS-ITER grid, a positive value provided here will end up in a positive B field in SOLPS-ITER coordinate system."""),

    'goat.vessel.readmeth': ('GOAT – Vessel', '', 'string',
        "<tt>'read_structure'</tt>", 'read_structure',
        """<tt>'read_structure'</tt> for <tt>structure.dat</tt> files. This is the only method currently supported."""),

    'goat.vessel.exclude': ('GOAT – Vessel', '', 'integer array',
        'empty', '[]',
        """List of structures in the vessel to be excluded from the vessel (indices must be the same as in <tt>structure.dat</tt>; those are also excluded when generating the bounding polygon)."""),

    'goat.vessel.refinevessel': ('GOAT – Vessel', '', 'integer (0 or 1)',
        '<tt>0</tt>', '0',
        """Set to true to refine the vessel (insert more nodes)."""),

    'goat.vessel.maxvesseldist': ('GOAT – Vessel', '', 'real',
        '<tt>0.01</tt>', '0.01',
        """Maximum distance between two nodes. If larger, nodes are added in between when refinement is enabled."""),

    'goat.vessel.minreffac': ('GOAT – Vessel', '', 'integer',
        '<tt>0</tt>', '0',
        """Minimal refinement factor for each edge. If zero, no effect. The value plus one gives the minimal number of edges into which each edge is split."""),

    'goat.vessel.TP': ('GOAT – Vessel', '', 'integer array',
        '<tt>[1, 2]</tt>', '[1, 2]',
        """Indices of which part of the structure should be considered as target plates. This should not account for structures excluded with <tt>goat.vessel.exclude</tt>."""),

    'goat.vessel.TPind': ('GOAT – Vessel', '', 'integer array',
        '<tt>[1, 2]</tt>', '[1, 2]',
        """Target plate enumerators."""),

    'goat.vessel.shapemeth': ('GOAT – Vessel', '', 'string',
        "<tt>'closedpolygon_smoothapproximation'</tt>", 'closedpolygon_smoothapproximation',
        """Method used to represent (and possibly approximate) the shape of the vessel."""),

    'goat.vessel.resx': ('GOAT – Vessel', '', 'integer',
        '<tt>100</tt>', '100',
        """Resolution in x-direction for the shape representation."""),

    'goat.vessel.resy': ('GOAT – Vessel', '', 'integer',
        '<tt>100</tt>', '100',
        """Resolution in y-direction for the shape representation."""),

    'goat.vessel.interpC': ('GOAT – Vessel', '', 'integer',
        '<tt>3</tt>', '3',
        """Only used for interpolant-based methods. Continuity order of the interpolant."""),

    'goat.vessel.interpM': ('GOAT – Vessel', '', 'integer',
        '<tt>6</tt>', '6',
        """Only used for interpolant-based methods. Order used to approximate derivatives to construct the interpolant function."""),

    'goat.vessel.offsetfracx': ('GOAT – Vessel', '', 'real',
        '<tt>0.1</tt>', '0.1',
        """Fractional offset to be taken from the minimal and maximal x-value of the original vessel polygon."""),

    'goat.vessel.offsetfracy': ('GOAT – Vessel', '', 'real',
        '<tt>0.1</tt>', '0.1',
        """Same as <tt>offsetfracx</tt>, but for the y-direction."""),

    'goat.vessel.xrange': ('GOAT – Vessel', '', 'real array',
        'empty', '[]',
        """Only used for interpolant-based methods. Range over which the interpolant can be evaluated (determined by max and min value in the array; may be overwritten)."""),

    'goat.vessel.yrange': ('GOAT – Vessel', '', 'real array',
        'empty', '[]',
        """Same as <tt>xrange</tt>, for the y-direction."""),

    'gg.verbosity': ('Grid Generation (GG)', 'General', 'integer',
        '<tt>1</tt>', '1',
        """The higher, the more information is printed (0 suppresses all)."""),

    'gg.vertexconstructionmethod': ('Grid Generation (GG)', 'General', 'string',
        "<tt>'independent'</tt>", 'independent',
        """How to construct the grid: <tt>'independent'</tt> treats each flux surface independently; <tt>'orthogonal'</tt> yields a largely orthogonal grid but needs dependency between mesh cells."""),

    'gg.cellconstructionmethod': ('Grid Generation (GG)', 'General', 'string',
        "<tt>'quads_triangles'</tt>", 'quads_triangles',
        """Method to determine grid cells starting from a given vertex distribution. <tt>'quads_triangles'</tt> is recommended."""),

    'gg.legalcellstyle': ('Grid Generation (GG)', 'General', 'string',
        "<tt>'graph'</tt>", 'graph',
        """How to check that cells are legal. <tt>'no'</tt>: no checks; <tt>'old'</tt>: deprecated method that catches most issues but not all; anything else: graph-based method, likely more expensive but captures all cell-overlap cases."""),

    'gg.TMcellgriddingorder': ('Grid Generation (GG)', 'General', 'string',
        "<tt>'sequential'</tt>", 'sequential',
        """Order in which to grid the topological mesh cells: <tt>'independent'</tt> (essentially random) or <tt>'sequential'</tt> (recommended; initial distributions are propagated through)."""),

    'gg.dogriddiagnostics': ('Grid Generation (GG)', 'General', 'integer (0 or 1)',
        '<tt>1</tt>', '1',
        """Run grid diagnostics (time consuming)."""),

    'gg.tm.readexistingTM': ('Grid Generation (GG)', 'Topological Mesh (Topomesh): I/O', 'integer (0 or 1)',
        '<tt>0</tt>', '0',
        """Read an existing topomesh file, whose full path is defined in <tt>gg.tm.TMfilepath</tt>."""),

    'gg.tm.readexistingtracers': ('Grid Generation (GG)', 'Topological Mesh (Topomesh): I/O', 'integer (0 or 1)',
        '<tt>0</tt>', '0',
        """Read existing field and vessel tracers instead of constructing new ones; only when restarting the topomesh from a previous one. Paths are given in <tt>gg.tm.TMfieldtracerfilepath</tt> and <tt>gg.tm.TMvesseltracerfilepath</tt>."""),

    'gg.tm.writedebugoutput': ('Grid Generation (GG)', 'Topological Mesh (Topomesh): I/O', 'integer (0 or 1)',
        '<tt>0</tt>', '0',
        """Write (many) more intermediate topomesh files for visual debugging."""),

    'gg.tm.TMfilepath': ('Grid Generation (GG)', 'Topological Mesh (Topomesh): I/O', 'string',
        "<tt>'topomesh.dat'</tt>", 'topomesh.dat',
        """Full path of the topomesh file to read."""),

    'gg.tm.TMfieldtracerfilepath': ('Grid Generation (GG)', 'Topological Mesh (Topomesh): I/O', 'string',
        "<tt>'./output/TMfieldtracer.dat'</tt>", './output/TMfieldtracer.dat',
        """Full path of the field tracer file."""),

    'gg.tm.TMvesseltracerfilepath': ('Grid Generation (GG)', 'Topological Mesh (Topomesh): I/O', 'string',
        "<tt>'./output/TMvesseltracer.dat'</tt>", './output/TMvesseltracer.dat',
        """Full path of the vessel tracer file."""),

    'gg.tm.field.resx': ('Grid Generation (GG)', 'Resolution and contouring', 'integer',
        '<tt>100</tt>', '100',
        """Resolution in x for 2D tracing of contours and extrema of the field."""),

    'gg.tm.field.resy': ('Grid Generation (GG)', 'Resolution and contouring', 'integer',
        '<tt>100</tt>', '100',
        """Resolution in y for 2D tracing of contours and extrema of the field."""),

    'gg.tm.vessel.resx': ('Grid Generation (GG)', 'Resolution and contouring', 'integer',
        '<tt>100</tt>', '100',
        """Same as field resolution, but for the vessel (x)."""),

    'gg.tm.vessel.resy': ('Grid Generation (GG)', 'Resolution and contouring', 'integer',
        '<tt>100</tt>', '100',
        """Same as field resolution, but for the vessel (y)."""),

    'gg.tm.contour.npmin': ('Grid Generation (GG)', 'Resolution and contouring', 'integer',
        '<tt>10</tt>', '10',
        """Minimal number of points of contours (when coarsening)."""),

    'gg.tm.contour.npmax': ('Grid Generation (GG)', 'Resolution and contouring', 'integer',
        '<tt>10000</tt>', '10000',
        """Maximal number of points of contours (when coarsening)."""),

    'gg.tm.contour.dl': ('Grid Generation (GG)', 'Resolution and contouring', 'real',
        '<tt>1e-3</tt>', '1e-3',
        """Desired uniform edge length."""),

    'gg.tm.field.donewton': ('Grid Generation (GG)', 'Refinement of extrema', 'integer (0 or 1)',
        '<tt>1</tt>', '1',
        """Refine extrema of the field with a Newton solver (may not always converge)."""),

    'gg.tm.vessel.donewton': ('Grid Generation (GG)', 'Refinement of extrema', 'integer (0 or 1)',
        '<tt>1</tt>', '1',
        """Same, for the vessel."""),

    'gg.tm.fieldtol': ('Grid Generation (GG)', 'Refinement of extrema', 'real',
        '<tt>1e-8</tt>', '1e-8',
        """Tolerance on field value of extrema: if the difference is below the tolerance, two extrema are considered to have exactly the same field value."""),

    'gg.tm.dotpvesselbased': ('Grid Generation (GG)', 'Refinement of extrema', 'integer (0 or 1)',
        '<tt>0</tt>', '0',
        """Do tangency point determination purely based on the current vessel polygons."""),

    'gg.tm.doadaptations': ('Grid Generation (GG)', 'Adaptations', 'integer (0 or 1)',
        '<tt>1</tt>', '1',
        """General switch to apply adaptations to the basic topological mesh (core/PF boundaries, optional region removal, tube merging, …)."""),

    'gg.tm.addcoreboundaries': ('Grid Generation (GG)', 'Adaptations', 'integer (0 or 1)',
        '<tt>1</tt>', '1',
        """Add additional core boundaries."""),

    'gg.tm.addPFboundaries': ('Grid Generation (GG)', 'Adaptations', 'integer (0 or 1)',
        '<tt>1</tt>', '1',
        """Add additional private-flux-like boundaries (at tangency points of which the contour does not enter the vessel)."""),

    'gg.tm.removecoreregions': ('Grid Generation (GG)', 'Adaptations', 'integer (0 or 1)',
        '<tt>1</tt>', '1',
        """Remove the innermost core regions."""),

    'gg.tm.removewidegridregions': ('Grid Generation (GG)', 'Adaptations', 'integer (0 or 1)',
        '<tt>1</tt>', '1',
        """Remove all regions that are not next to a separatrix."""),

    'gg.tm.removenoncoreregions': ('Grid Generation (GG)', 'Adaptations', 'integer (0 or 1)',
        '<tt>0</tt>', '0',
        """Remove non-core regions."""),

    'gg.tm.cbnd.frac': ('Grid Generation (GG)', 'Adaptations', 'real',
        '<tt>0.2</tt>', '0.2',
        """Fraction in field value between the core and the connecting X-point (1: tangency point, 0: other PF boundary, e.g. separatrix)."""),

    'gg.tm.PFbnd.frac': ('Grid Generation (GG)', 'Adaptations', 'real',
        '<tt>0.2</tt>', '0.2',
        """Fraction in field value between the outer PF boundary and the tangency point."""),

    'gg.tm.mergetubes': ('Grid Generation (GG)', 'Tube merging and separatrix simplification', 'integer (0 or 1)',
        '<tt>0</tt>', '0',
        """Apply general tube merging."""),

    'gg.tm.mergetubes.meth': ('Grid Generation (GG)', 'Tube merging and separatrix simplification', 'string',
        "<tt>'extensive'</tt>", 'extensive',
        """Method to merge tubes: <tt>'extensive'</tt> considers several tubes at once and often gives nicer tubes, but may fail to merge when cycles are present in the tube graph; <tt>'local'</tt> considers only two tubes at a time and can merge more pairs, but may lead to 'uglier' tubes."""),

    'gg.tm.mergetubes.allowseparatrix': ('Grid Generation (GG)', 'Tube merging and separatrix simplification', 'integer (0 or 1)',
        '<tt>0</tt>', '0',
        """Allow merging over the separatrix in the general merge case."""),

    'gg.tm.mergetubes.allowcore': ('Grid Generation (GG)', 'Tube merging and separatrix simplification', 'integer (0 or 1)',
        '<tt>0</tt>', '0',
        """Same as for the separatrix, but for core contours."""),

    'gg.tm.mergetubes.allowpf': ('Grid Generation (GG)', 'Tube merging and separatrix simplification', 'integer (0 or 1)',
        '<tt>0</tt>', '0',
        """Same as for the separatrix, but for PF contours."""),

    'gg.tm.mergetubes.oldstyle': ('Grid Generation (GG)', 'Tube merging and separatrix simplification', 'integer (0 or 1)',
        '<tt>0</tt>', '0',
        """Use old-style tube merging."""),

    'gg.tm.dpsimintubes': ('Grid Generation (GG)', 'Tube merging and separatrix simplification', 'real',
        '<tt>0.0</tt>', '0.0',
        """Minimal psi difference for topomesh tubes, below which merging is attempted. Zero to ignore."""),

    'gg.tm.lradmintubes': ('Grid Generation (GG)', 'Tube merging and separatrix simplification', 'real',
        '<tt>0.0</tt>', '0.0',
        """Minimal radial length for topomesh tubes, below which merging is attempted. Zero to ignore. (Read twice in the source; harmless.)"""),

    'gg.tm.simplifyseparatrix': ('Grid Generation (GG)', 'Tube merging and separatrix simplification', 'integer (0 or 1)',
        '<tt>0</tt>', '0',
        """Simplify the separatrix (remove short separatrix faces)."""),

    'gg.tm.simplifyseparatrix.lpolsepmin': ('Grid Generation (GG)', 'Tube merging and separatrix simplification', 'real',
        '<tt>0.0</tt>', '0.0',
        """Minimal separatrix face length in poloidal direction. If lower, separatrix faces can be removed during the separatrix simplification step."""),

    'gg.tm.removevesselregions': ('Grid Generation (GG)', 'Vessel region removal', 'integer (0 or 1)',
        '<tt>0</tt>', '0',
        """Remove regions that are adjacent to some user-specified vessel region."""),

    'gg.tm.rvrvesselIDs': ('Grid Generation (GG)', 'Vessel region removal', 'integer array',
        'empty', '[]',
        """IDs, as specified in the <tt>structure.dat</tt> or <tt>vessel.dat</tt> file, to consider."""),

    'gg.tm.rvrfullycovered': ('Grid Generation (GG)', 'Vessel region removal', 'integer (0 or 1)',
        '<tt>0</tt>', '0',
        """If true, a face is only considered if it is fully covered by one (or multiple) defined vessel IDs."""),

    'gg.tm.rvrretain': ('Grid Generation (GG)', 'Vessel region removal', 'integer (0 or 1)',
        '<tt>0</tt>', '0',
        """Retain tubes instead of deleting them, and delete all others."""),

    'gg.tm.rvrdocascade': ('Grid Generation (GG)', 'Vessel region removal', 'integer (0 or 1)',
        '<tt>0</tt>', '0',
        """Delete not only marked tubes, but also tubes that connect to them (cascade the deletion) in the direction set by <tt>rvrcascadedir</tt>."""),

    'gg.tm.rvrcascadedir': ('Grid Generation (GG)', 'Vessel region removal', 'string',
        "<tt>'none'</tt>", 'none',
        """<tt>'upwards'</tt> for tubes with higher psi value, <tt>'downwards'</tt> for lower, <tt>'none'</tt> for no cascade."""),

    'gg.tm.alignvesselparts': ('Grid Generation (GG)', 'Aligned vessel parts (AVP)', 'integer (0 or 1)',
        '<tt>0</tt>', '0',
        """Define certain vessel parts as aligned faces with a certain flux surface value and ID. Only certain boundary faces are considered (typically those near type 2 tangency points). Done only after the initial topological mesh construction, as it triggers profound adaptation of the topomesh."""),

    'gg.tm.avpminangle': ('Grid Generation (GG)', 'Aligned vessel parts (AVP)', 'real',
        '<tt>0.0</tt>', '0.0',
        """Minimum angle (in degrees) of boundary edges w.r.t. the magnetic field. If below, the edge is considered a potential aligned part."""),

    'gg.tm.avprefinevessel': ('Grid Generation (GG)', 'Aligned vessel parts (AVP)', 'integer (0 or 1)',
        '<tt>0</tt>', '0',
        """(Deprecated) Refine vessel boundaries, similar to full vessel refinement."""),

    'gg.tm.avpmaxvesseldist': ('Grid Generation (GG)', 'Aligned vessel parts (AVP)', 'real',
        '<tt>1e-2</tt> [m]', '1e-2',
        """(Deprecated) Maximal vessel edge length."""),

    'gg.tm.avpminreffac': ('Grid Generation (GG)', 'Aligned vessel parts (AVP)', 'integer',
        '<tt>0</tt>', '0',
        """(Deprecated) Minimal refinement factor for vessel edge refinement."""),

    'gg.labels.structurebased': ('Grid Generation (GG)', 'Label translation', 'integer (0 or 1)',
        '<tt>0</tt>', '0',
        """Base labels on structure IDs."""),

    'gg.labels.forceSOLPStopology': ('Grid Generation (GG)', 'Label translation', 'integer (0 or 1)',
        '<tt>0</tt>', '0',
        """Force a certain topology for region translation etc."""),

    'gg.labels.SOLPStopology': ('Grid Generation (GG)', 'Label translation', 'string',
        'empty string', '',
        """Desired topology: <tt>'general'</tt>, <tt>'linear'</tt>, <tt>'limiter'</tt>, <tt>'single_null'</tt>, <tt>'double_null'</tt>."""),

    'gg.vd.contouring.resx': ('Grid Generation (GG)', 'Contouring and streamline tracing', 'integer',
        '<tt>100</tt>', '100',
        """Contouring resolution in x within the grid generator."""),

    'gg.vd.contouring.resy': ('Grid Generation (GG)', 'Contouring and streamline tracing', 'integer',
        '<tt>100</tt>', '100',
        """Contouring resolution in y within the grid generator."""),

    'gg.vd.contouring.coarsen': ('Grid Generation (GG)', 'Contouring and streamline tracing', 'integer (0 or 1)',
        '<tt>0</tt>', '0',
        """Coarsen contours."""),

    'gg.vd.orthlinetracing.step': ('Grid Generation (GG)', 'Contouring and streamline tracing', 'real',
        '<tt>0.5</tt>', '0.5',
        """Step size of the orthogonal streamline tracer."""),

    'gg.vd.orthlinetracing.nsteps': ('Grid Generation (GG)', 'Contouring and streamline tracing', 'integer',
        '<tt>2000</tt>', '2000',
        """Number of steps of the orthogonal streamline tracer."""),

    'gg.vd.pd.type': ('Grid Generation (GG)', 'Poloidal vertex distribution', 'string',
        "<tt>'densitybased'</tt>", 'densitybased',
        """<tt>'uniform'</tt> for a uniform distribution; <tt>'densitybased'</tt> for a non-uniform distribution based on a predefined node density distribution function."""),

    'gg.vd.pd.distribution.plftype': ('Grid Generation (GG)', 'Poloidal vertex distribution', 'string',
        "<tt>'target'</tt>", 'target',
        """Type of attraction at the plasma-facing location for the density-based distribution."""),

    'gg.vd.pd.distribution.facelength': ('Grid Generation (GG)', 'Poloidal vertex distribution', 'real',
        '<tt>4e-2</tt>', '4e-2',
        """Face length for the <tt>'uniform'</tt> distribution."""),

    'gg.vd.pd.distribution.decaylengthplf': ('Grid Generation (GG)', 'Poloidal vertex distribution', 'real',
        '<tt>0.05</tt>', '0.05',
        """Decay length from the vessel for the <tt>'densitybased'</tt> option."""),

    'gg.vd.pd.distribution.decaylengthxp': ('Grid Generation (GG)', 'Poloidal vertex distribution', 'real',
        '<tt>0.05</tt>', '0.05',
        """Decay length from the X-point for the <tt>'densitybased'</tt> option."""),

    'gg.vd.pd.distribution.vdpdincludexp': ('Grid Generation (GG)', 'Poloidal vertex distribution', 'integer (0 or 1)',
        '<tt>0</tt>', '0',
        """Include X-points as attraction points."""),

    'gg.vd.pd.distribution.points.x': ('Grid Generation (GG)', 'Poloidal vertex distribution', 'real array',
        'empty', '[]',
        """x coordinates of additional attraction points (<tt>'densitybased'</tt> option)."""),

    'gg.vd.pd.distribution.points.y': ('Grid Generation (GG)', 'Poloidal vertex distribution', 'real array',
        'empty', '[]',
        """y coordinates of additional attraction points."""),

    'gg.vd.pd.distribution.points.d': ('Grid Generation (GG)', 'Poloidal vertex distribution', 'real array',
        'empty', '[]',
        """Decay lengths of additional attraction points."""),

    'gg.vd.pd.distribution.points.val': ('Grid Generation (GG)', 'Poloidal vertex distribution', 'real array',
        'empty', '[]',
        """Desired density at the additional attraction points."""),

    'gg.vd.pd.distribution.densityatvessel': ('Grid Generation (GG)', 'Poloidal vertex distribution', 'real',
        '<tt>250.0</tt>', '250.0',
        """Desired density at the vessel boundary."""),

    'gg.vd.pd.distribution.densityatxp': ('Grid Generation (GG)', 'Poloidal vertex distribution', 'real',
        '<tt>250.0</tt>', '250.0',
        """Desired density at the X-point."""),

    'gg.vd.pd.distribution.densityatinf': ('Grid Generation (GG)', 'Poloidal vertex distribution', 'real',
        '<tt>10.0</tt>', '10.0',
        """Desired density far from the vessel boundary."""),

    'gg.vd.rd.type': ('Grid Generation (GG)', 'Radial vertex distribution', 'string',
        "<tt>'uniform'</tt>", 'uniform',
        """Same options as the poloidal type (<tt>'uniform'</tt> or <tt>'densitybased'</tt>)."""),

    'gg.vd.rd.distribution.doxp': ('Grid Generation (GG)', 'Radial vertex distribution', 'integer (0 or 1)',
        '<tt>0</tt>', '0',
        """Include X-points (for refinement in the core region)."""),

    'gg.vd.rd.distribution.dosp': ('Grid Generation (GG)', 'Radial vertex distribution', 'integer (0 or 1)',
        '<tt>1</tt>', '1',
        """Include strike points (for refinement near targets)."""),

    'gg.vd.rd.distribution.fieldwidth': ('Grid Generation (GG)', 'Radial vertex distribution', 'real',
        '<tt>4e-3</tt>', '4e-3',
        """Desired field width for the uniform distribution."""),

    'gg.vd.rd.distribution.facelength': ('Grid Generation (GG)', 'Radial vertex distribution', 'real',
        '<tt>0.01</tt>', '0.01',
        """Desired face length for the uniform distribution."""),

    'gg.vd.rd.distribution.decaylengthxp': ('Grid Generation (GG)', 'Radial vertex distribution', 'real',
        '<tt>0.005</tt>', '0.005',
        """Decay length parameter at the X-point."""),

    'gg.vd.rd.distribution.densityatxp': ('Grid Generation (GG)', 'Radial vertex distribution', 'real',
        '<tt>2500.0</tt>', '2500.0',
        """Desired density at the separatrix / X-point."""),

    'gg.vd.rd.distribution.decaylengthsp': ('Grid Generation (GG)', 'Radial vertex distribution', 'real',
        '<tt>0.1</tt>', '0.1',
        """Decay length parameter at the strike points."""),

    'gg.vd.rd.distribution.densityatsp': ('Grid Generation (GG)', 'Radial vertex distribution', 'real',
        '<tt>1000.0</tt>', '1000.0',
        """Desired density at the strike points."""),

    'gg.vd.rd.distribution.densityatinf': ('Grid Generation (GG)', 'Radial vertex distribution', 'real',
        '<tt>250.0</tt>', '250.0',
        """Density far from the separatrix."""),

    'gg.vd.rd.distribution.points.x': ('Grid Generation (GG)', 'Radial vertex distribution', 'real array',
        'empty', '[]',
        """x coordinates of additional attraction points."""),

    'gg.vd.rd.distribution.points.y': ('Grid Generation (GG)', 'Radial vertex distribution', 'real array',
        'empty', '[]',
        """y coordinates of additional attraction points."""),

    'gg.vd.rd.distribution.points.d': ('Grid Generation (GG)', 'Radial vertex distribution', 'real array',
        'empty', '[]',
        """Decay lengths of additional attraction points."""),

    'gg.vd.rd.distribution.points.val': ('Grid Generation (GG)', 'Radial vertex distribution', 'real array',
        'empty', '[]',
        """Desired density at the additional attraction points."""),

    'gg.adap.extendtptubes': ('Grid Generation (GG)', 'Flux tube extension (cut cells)', 'integer (0 or 1)',
        '<tt>1</tt>', '1',
        """Extend tubes at the tangency point side to include (part of) the vessel from both sides of type 1 tangency points."""),

    'gg.adap.extendvesseltubes': ('Grid Generation (GG)', 'Flux tube extension (cut cells)', 'integer (0 or 1)',
        '<tt>0</tt>', '0',
        """Extend any tube at the vessel edges that complies with the marking criterion."""),

    'gg.adap.evt.maxvessellength': ('Grid Generation (GG)', 'Flux tube extension (cut cells)', 'real',
        '<tt>0.2</tt>', '0.2',
        """Maximum L2-based vessel segment length before the tube is extended."""),

    'gg.adap.evt.noBL': ('Grid Generation (GG)', 'Flux tube extension (cut cells)', 'integer (0 or 1)',
        '<tt>1</tt>', '1',
        """If true, do not apply any boundary layer at extended tubes (typically not desired). Only has effect if boundary layers are applied."""),

    'gg.vd.removefluxsurfaces': ('Grid Generation (GG)', 'Flux surface removal', 'integer (0 or 1)',
        '<tt>1</tt>', '1',
        """(Deprecated) Remove flux surfaces."""),

    'gg.vd.rfs.mark.psitol': ('Grid Generation (GG)', 'Flux surface removal', 'real',
        '<tt>1e-4</tt>', '1e-4',
        """(Deprecated) Absolute tolerance for the difference in flux value between flux surfaces (if below, one is removed)."""),

    'gg.vd.rfs.mark.psirattol': ('Grid Generation (GG)', 'Flux surface removal', 'real',
        '<tt>1e-1</tt>', '1e-1',
        """(Deprecated) Maximal ratio between flux surface differences (and inverse); if above/below, one is removed."""),

    'gg.vd.removenarrowboundarytriangles': ('Grid Generation (GG)', 'Boundary triangle removal', 'integer (0 or 1)',
        '<tt>1</tt>', '1',
        """Remove narrow boundary triangles."""),

    'gg.vd.rnbt.mark.criterion': ('Grid Generation (GG)', 'Boundary triangle removal', 'string',
        "<tt>'angle'</tt>", 'angle',
        """Criterion for removal; typically <tt>'angle'</tt> (if too small, remove the triangle)."""),

    'gg.vd.rnbt.mark.minangle': ('Grid Generation (GG)', 'Boundary triangle removal', 'real',
        '<tt>15·π/180</tt> (rad)', '0.2617993878',
        """Minimal angle (too small: removed). The source comment states the input is in degrees, but the default is set in radians."""),

    'gg.vd.removefaces': ('Grid Generation (GG)', 'Small face removal', 'integer (0 or 1)',
        '<tt>0</tt>', '0',
        """Remove small faces."""),

    'gg.vd.rf.criterion': ('Grid Generation (GG)', 'Small face removal', 'string',
        "<tt>'facelength_radial_bnd'</tt>", 'facelength_radial_bnd',
        """Criterion to remove faces. Typically <tt>'facelength_radial_bnd'</tt> to remove too narrow radial faces at the boundary."""),

    'gg.vd.rf.minlength': ('Grid Generation (GG)', 'Small face removal', 'real',
        '<tt>2e-3</tt> [m]', '2e-3',
        """Minimal length of these faces."""),

    'gg.ref.meth': ('Grid Generation (GG)', 'Boundary layer (BL) refinement', 'string',
        "<tt>'no'</tt>", 'no',
        """Refinement method: <tt>'no'</tt> (no additional refinement) or <tt>'lengthbased'</tt> (based on min and max length distributions)."""),

    'gg.ref.LB.lengthtype': ('Grid Generation (GG)', 'Boundary layer (BL) refinement', 'string',
        "<tt>'euler'</tt>", 'euler',
        """Which type of length to consider: <tt>'euler'</tt> is the classical Eulerian length (L2 norm); <tt>'radial'</tt> is projected in radial direction (absolute value taken)."""),

    'gg.ref.readexistingrefdata': ('Grid Generation (GG)', 'Boundary layer (BL) refinement', 'integer (0 or 1)',
        '<tt>0</tt>', '0',
        """Read existing refinement data from <tt>gg.ref.refdatafile</tt>."""),

    'gg.ref.refdatafile': ('Grid Generation (GG)', 'Boundary layer (BL) refinement', 'string',
        "<tt>''./output/refdataTM.dat'</tt>", './output/refdataTM.dat',
        """Refinement data file."""),

    'gg.ref.BL.dotarget': ('Grid Generation (GG)', 'Boundary layer (BL) refinement', 'integer (0 or 1)',
        '<tt>0</tt>', '0',
        """Do BL refinement at targets."""),

    'gg.ref.BL.dovessel': ('Grid Generation (GG)', 'Boundary layer (BL) refinement', 'integer (0 or 1)',
        '<tt>0</tt>', '0',
        """Do BL refinement at far vessel boundaries."""),

    'gg.ref.BL.dostructure': ('Grid Generation (GG)', 'Boundary layer (BL) refinement', 'integer (0 or 1)',
        '<tt>0</tt>', '0',
        """Do BL refinement on user-specified structures."""),

    'gg.ref.BL.nctarget': ('Grid Generation (GG)', 'Boundary layer (BL) refinement', 'integer',
        '<tt>0</tt>', '0',
        """Number of desired boundary layer cells at the target."""),

    'gg.ref.BL.ncvessel': ('Grid Generation (GG)', 'Boundary layer (BL) refinement', 'integer',
        '<tt>0</tt>', '0',
        """Number of desired boundary layer cells at the vessel."""),

    'gg.ref.BL.ncstructure': ('Grid Generation (GG)', 'Boundary layer (BL) refinement', 'integer',
        '<tt>0</tt>', '0',
        """Number of desired boundary layer cells at the structures."""),

    'gg.ref.BL.dltarget': ('Grid Generation (GG)', 'Boundary layer (BL) refinement', 'real array',
        'empty (fill value <tt>0.001</tt> [m])', '[]',
        """Desired lengths of the BL cells at the target."""),

    'gg.ref.BL.dlvessel': ('Grid Generation (GG)', 'Boundary layer (BL) refinement', 'real array',
        'empty (fill value <tt>0.01</tt> [m])', '[]',
        """Desired lengths of the BL cells at the vessel."""),

    'gg.ref.BL.dlstructure': ('Grid Generation (GG)', 'Boundary layer (BL) refinement', 'real array',
        'empty (fill value <tt>0.001</tt> [m])', '[]',
        """Desired lengths of the BL cells at the structures."""),

    'gg.ref.BL.dllengthbased': ('Grid Generation (GG)', 'Boundary layer (BL) refinement', 'integer (0 or 1)',
        'not set by defaults', '0',
        """Desired length is specified in classic Euler length or not (if not, the length type is taken)."""),

    'gg.ref.BL.structureID': ('Grid Generation (GG)', 'Boundary layer (BL) refinement', 'integer array',
        'empty', '[]',
        """Structure-based BL: the structure labels (as specified in the input structure file) at which refinement should be done."""),

    'gg.ref.LB.doxp': ('Grid Generation (GG)', 'Length-based refinement: Poloidal Refinement', 'integer (0 or 1)',
        '<tt>1</tt>', '1',
        """Refine near X-points (X-points are added)."""),

    'gg.ref.LB.dovessel': ('Grid Generation (GG)', 'Length-based refinement: Poloidal Refinement', 'integer (0 or 1)',
        '<tt>0</tt>', '0',
        """Refine near (specified) vessel vertices."""),

    'gg.ref.LB.Lmininf': ('Grid Generation (GG)', 'Length-based refinement: Poloidal Refinement', 'real',
        '<tt>0.0</tt>', '0.0',
        """Minimal length at infinity [m]."""),

    'gg.ref.LB.Lmaxinf': ('Grid Generation (GG)', 'Length-based refinement: Poloidal Refinement', 'real',
        '<tt>100</tt>', '100',
        """Maximal length at infinity [m]."""),

    'gg.ref.LB.Lminxp': ('Grid Generation (GG)', 'Length-based refinement: Poloidal Refinement', 'real',
        '<tt>0.0</tt>', '0.0',
        """Minimal length at the X-point [m]."""),

    'gg.ref.LB.Lmaxxp': ('Grid Generation (GG)', 'Length-based refinement: Poloidal Refinement', 'real',
        '<tt>100</tt>', '100',
        """Maximal length at the X-point [m]."""),

    'gg.ref.LB.decaylengthxp': ('Grid Generation (GG)', 'Length-based refinement: Poloidal Refinement', 'real',
        '<tt>0.1</tt>', '0.1',
        """Decay length at the X-point (larger: wider influence) [m]."""),

    'gg.ref.LB.Lminstructure': ('Grid Generation (GG)', 'Length-based refinement: Poloidal Refinement', 'real array',
        'empty', '[]',
        """Minimal length on structure <i>i</i> (similar for vertices) [m]."""),

    'gg.ref.LB.Lmaxstructure': ('Grid Generation (GG)', 'Length-based refinement: Poloidal Refinement', 'real array',
        'empty', '[]',
        """Maximal length on structure <i>i</i> [m]."""),

    'gg.ref.LB.decaylengthstructure': ('Grid Generation (GG)', 'Length-based refinement: Poloidal Refinement', 'real array',
        'empty', '[]',
        """Decay length on structure <i>i</i> [m]."""),

    'gg.ref.LB.structureIDs': ('Grid Generation (GG)', 'Length-based refinement: Poloidal Refinement', 'integer array',
        'empty', '[]',
        """Structure IDs of vessel structures to include."""),

    'gg.ref.LB.vertIDs': ('Grid Generation (GG)', 'Length-based refinement: Poloidal Refinement', 'integer array',
        'empty', '[]',
        """Vessel vertex IDs of vessel vertices to include, as specified in the <tt>structure.dat</tt> file (some may not be included if deleted during vessel polygon construction)."""),

    'gg.ref.LB.points.x': ('Grid Generation (GG)', 'Length-based refinement: Poloidal Refinement', 'real array',
        'empty', '[]',
        """x coordinates of points <i>k</i> at which poloidal refinement distribution functions are specified."""),

    'gg.ref.LB.points.y': ('Grid Generation (GG)', 'Length-based refinement: Poloidal Refinement', 'real array',
        'empty', '[]',
        """y coordinates of the points."""),

    'gg.ref.LB.points.d': ('Grid Generation (GG)', 'Length-based refinement: Poloidal Refinement', 'real array',
        'empty', '[]',
        """Decay lengths at the points [m]."""),

    'gg.ref.LB.points.Lmin': ('Grid Generation (GG)', 'Length-based refinement: Poloidal Refinement', 'real array',
        'empty', '[]',
        """Desired minimal lengths at the points [m]."""),

    'gg.ref.LB.points.Lmax': ('Grid Generation (GG)', 'Length-based refinement: Poloidal Refinement', 'real array',
        'empty', '[]',
        """Desired maximal lengths at the points [m]."""),

    'gg.radref.meth': ('Grid Generation (GG)', 'Radial Refinement', 'string',
        "<tt>'no'</tt>", 'no',
        """Radial refinement method (same options as the poloidal one)."""),

    'gg.radref.LB.lengthtype': ('Grid Generation (GG)', 'Radial Refinement', 'string',
        "<tt>'euler'</tt>", 'euler',
        """Type of length to consider (see poloidal option)."""),

    'gg.radref.LB.dosp': ('Grid Generation (GG)', 'Radial Refinement', 'integer (0 or 1)',
        '<tt>1</tt>', '1',
        """Refine near strike points."""),

    'gg.radref.LB.Lmininf': ('Grid Generation (GG)', 'Radial Refinement', 'real',
        '<tt>0.0</tt>', '0.0',
        """Minimal length at infinity [m]."""),

    'gg.radref.LB.Lmaxinf': ('Grid Generation (GG)', 'Radial Refinement', 'real',
        '<tt>100</tt>', '100',
        """Maximal length at infinity [m]."""),

    'gg.radref.LB.Lminsp': ('Grid Generation (GG)', 'Radial Refinement', 'real',
        '<tt>0.0</tt>', '0.0',
        """Minimal length at the strike point [m]."""),

    'gg.radref.LB.Lmaxsp': ('Grid Generation (GG)', 'Radial Refinement', 'real',
        '<tt>100</tt>', '100',
        """Maximal length at the strike point [m]."""),

    'gg.radref.LB.decaylengthsp': ('Grid Generation (GG)', 'Radial Refinement', 'real',
        '<tt>0.1</tt>', '0.1',
        """Decay length at the strike point (larger: wider influence) [m]."""),

    'gg.radref.BL.dosp': ('Grid Generation (GG)', 'Radial Refinement', 'integer (0 or 1)',
        '<tt>0</tt>', '0',
        """Do BL refinement at strike points."""),

    'gg.radref.BL.ncsp': ('Grid Generation (GG)', 'Radial Refinement', 'integer',
        '<tt>0</tt>', '0',
        """Number of desired boundary layer cells at the strike point."""),

    'gg.radref.BL.dlsp': ('Grid Generation (GG)', 'Radial Refinement', 'real array',
        'empty', '[]',
        """Desired lengths of these cells [m]."""),

    'gg.radref.BL.dllengthbased': ('Grid Generation (GG)', 'Radial Refinement', 'integer (0 or 1)',
        'not set by defaults', '0',
        """Desired length is specified in classic Euler length (1) or not (0). If not, the length type is taken."""),

    'gd.main.runtype': ('Grid Deformation (GD)', '', 'string',
        "<tt>'optimize'</tt>", 'optimize',
        """Type of run for grid deformation. Currently only <tt>'optimize'</tt> is available; may be extended in the future."""),

    'gd.main.gridtype': ('Grid Deformation (GD)', '', 'string',
        "<tt>'plasma'</tt>", 'plasma',
        """Only available option is plasma edge grid (<tt>'plasma'</tt>)."""),

    'gd.main.meth': ('Grid Deformation (GD)', '', 'string',
        "<tt>'KKT'</tt>", 'KKT',
        """Method to solve the optimization problem when using <tt>'optimize'</tt> as runtype. Only <tt>'KKT'</tt> is supported, though augmented Lagrangian is also available."""),

    'gd.main.designoptionsfile': ('Grid Deformation (GD)', '', 'string',
        "<tt>'./GOAToptions.dat'</tt>", './GOAToptions.dat',
        """File to read design options."""),

    'gd.main.gridoptionsfile': ('Grid Deformation (GD)', '', 'string',
        "<tt>'./GOAToptions.dat'</tt>", './GOAToptions.dat',
        """File to read grid options."""),

    'gd.main.magneticfieldoptionsfile': ('Grid Deformation (GD)', '', 'string',
        "<tt>'./GOAToptions.dat'</tt>", './GOAToptions.dat',
        """File to read magnetic field options."""),

    'gd.main.numparamsoptionsfile': ('Grid Deformation (GD)', '', 'string',
        "<tt>'./GOAToptions.dat'</tt>", './GOAToptions.dat',
        """File to read numerical parameter options."""),

    'gd.main.environmentoptionsfile': ('Grid Deformation (GD)', '', 'string',
        "<tt>'./GOAToptions.dat'</tt>", './GOAToptions.dat',
        """File to read other environment options."""),

    'gd.main.export': ('Grid Deformation (GD)', '', 'integer',
        '<tt>1</tt>', '1',
        """Export the results in a certain format to a specified file (can be true or false). See also the SetExportOptions subroutine in this file.
<i>Not in switches.tex; read by ReadRunfileOptions (gdmod_userinput.F90) into export.</i>"""),

    'gd.design.dv.type': ('Grid Deformation (GD)', 'Design', 'string',
        '<tt>coordinates</tt>', 'coordinates',
        """Type of design variables. Currently, only 'coordinates' is available.
<i>Not in switches.tex; read by ReadDesignVariableOptions (gdmod_userinput.F90) into type.</i>"""),

    'gd.design.cfv.type': ('Grid Deformation (GD)', 'Cost function', 'string',
        '<tt>LR_FAD</tt>', 'LR_FAD',
        """Cost function type (e.g. LR_FAD, LR, LR2, ...) See gdmod_costfunction to see which cost functions are available.
<i>Not in switches.tex; read by ReadCostFunctionOptions (gdmod_userinput.F90) into type.</i>"""),

    'gd.design.cfv.par.LR.lambda': ('Grid Deformation (GD)', 'Cost function: length ratio (LR)', 'real',
        '<tt>0</tt>', '0',
        """Cost function scaling constant.
<i>Not in switches.tex; read by ReadCostFunctionOptionsLR (gdmod_userinput.F90) into lambda.</i>"""),

    'gd.design.cfv.par.LR.eta': ('Grid Deformation (GD)', 'Cost function: length ratio (LR)', 'real',
        '<tt>1e-5</tt>', '1e-5',
        """Length scale for cost function denominator.
<i>Not in switches.tex; read by ReadCostFunctionOptionsLR (gdmod_userinput.F90) into eta.</i>"""),

    'gd.design.cfv.par.LR.dovesseledges': ('Grid Deformation (GD)', 'Cost function: length ratio (LR)', 'integer (0 or 1)',
        '<tt>0</tt>', '0',
        """Include vessel edges into cost function?
<i>Not in switches.tex; read by ReadCostFunctionOptionsLR (gdmod_userinput.F90) into dovessel.</i>"""),

    'gd.design.cfv.par.LR.biasatvessel': ('Grid Deformation (GD)', 'Cost function: length ratio (LR)', 'real',
        '<tt>1</tt>', '1',
        """Desired bias at the vessel.
<i>Not in switches.tex; read by ReadCostFunctionOptionsLR (gdmod_userinput.F90) into biasatvessel.</i>"""),

    'gd.design.cfv.par.LR.lengthparam': ('Grid Deformation (GD)', 'Cost function: length ratio (LR)', 'real',
        '<tt>0.1</tt>', '0.1',
        """Decay length.
<i>Not in switches.tex; read by ReadCostFunctionOptionsLR (gdmod_userinput.F90) into lengthparam.</i>"""),

    'gd.design.cfv.par.LR.writedata': ('Grid Deformation (GD)', 'Cost function: length ratio (LR)', 'integer',
        '<tt>1</tt>', '1',
        """Write out cost function data for debugging.
<i>Not in switches.tex; read by ReadCostFunctionOptionsLR (gdmod_userinput.F90) into writedata.</i>"""),

    'gd.design.cfv.par.LRrad.lambda': ('Grid Deformation (GD)', 'Cost function: radial length ratio (LRrad)', 'real',
        '<tt>0</tt>', '0',
        """Cost function scaling constant.
<i>Not in switches.tex; read by ReadCostFunctionOptionsLRrad (gdmod_userinput.F90) into lambda.</i>"""),

    'gd.design.cfv.par.LRrad.eta': ('Grid Deformation (GD)', 'Cost function: radial length ratio (LRrad)', 'real',
        '<tt>1e-5</tt>', '1e-5',
        """Length scale for cost function denominator.
<i>Not in switches.tex; read by ReadCostFunctionOptionsLRrad (gdmod_userinput.F90) into eta.</i>"""),

    'gd.design.cfv.par.LRrad.includecutcellfaces': ('Grid Deformation (GD)', 'Cost function: radial length ratio (LRrad)', 'integer (0 or 1)',
        '<tt>1</tt>', '1',
        """Include cut cell faces in the cost function.
<i>Not in switches.tex; read by ReadCostFunctionOptionsLRrad (gdmod_userinput.F90) into includecutcellfaces.</i>"""),

    'gd.design.cfv.par.LRrad.excludedomainfaces': ('Grid Deformation (GD)', 'Cost function: radial length ratio (LRrad)', 'integer (0 or 1)',
        '<tt>1</tt>', '1',
        """Exclude all faces that lie strictly in the domain (i.e. only faces with at least one boundary vertex are considered)
<i>Not in switches.tex; read by ReadCostFunctionOptionsLRrad (gdmod_userinput.F90) into excludedomainfaces.</i>"""),

    'gd.design.cfv.par.FAD.lambda': ('Grid Deformation (GD)', 'Cost function: face angle difference (FAD)', 'real',
        '<tt>0</tt>', '0',
        """Cost function scaling constant.
<i>Not in switches.tex; read by ReadCostFunctionOptionsFAD (gdmod_userinput.F90) into lambda.</i>"""),

    'gd.design.cfv.par.FAD.weightatinf': ('Grid Deformation (GD)', 'Cost function: face angle difference (FAD)', 'real',
        '<tt>1</tt>', '1',
        """Weight very far way from vessel.
<i>Not in switches.tex; read by ReadCostFunctionOptionsFAD (gdmod_userinput.F90) into weightatinf.</i>"""),

    'gd.design.cfv.par.FAD.weightatvessel': ('Grid Deformation (GD)', 'Cost function: face angle difference (FAD)', 'real',
        '<tt>1</tt>', '1',
        """Weight at vessel boundary.
<i>Not in switches.tex; read by ReadCostFunctionOptionsFAD (gdmod_userinput.F90) into weightatvessel.</i>"""),

    'gd.design.cfv.par.FAD.decaylength': ('Grid Deformation (GD)', 'Cost function: face angle difference (FAD)', 'real',
        '<tt>1</tt>', '1',
        """Characteristic decay length over which the weight decays from vessel to infinity value.
<i>Not in switches.tex; read by ReadCostFunctionOptionsFAD (gdmod_userinput.F90) into decaylength.</i>"""),

    'gd.design.cfv.par.FAD.writedata': ('Grid Deformation (GD)', 'Cost function: face angle difference (FAD)', 'integer',
        '<tt>1</tt>', '1',
        """Write out cost function data for debugging.
<i>Not in switches.tex; read by ReadCostFunctionOptionsFAD (gdmod_userinput.F90) into writedata.</i>"""),

    'gd.design.cfv.par.FA.lambda': ('Grid Deformation (GD)', 'Cost function: face angle (FA)', 'real',
        '<tt>0</tt>', '0',
        """Cost function scaling constant.
<i>Not in switches.tex; read by ReadCostFunctionOptionsFA (gdmod_userinput.F90) into lambda.</i>"""),

    'gd.design.cfv.par.FA.weightatinf': ('Grid Deformation (GD)', 'Cost function: face angle (FA)', 'real',
        '<tt>1</tt>', '1',
        """Weight very far way from vessel.
<i>Not in switches.tex; read by ReadCostFunctionOptionsFA (gdmod_userinput.F90) into weightatinf.</i>"""),

    'gd.design.cfv.par.FA.weightatvessel': ('Grid Deformation (GD)', 'Cost function: face angle (FA)', 'real',
        '<tt>1</tt>', '1',
        """Weight at vessel boundary.
<i>Not in switches.tex; read by ReadCostFunctionOptionsFA (gdmod_userinput.F90) into weightatvessel.</i>"""),

    'gd.design.cfv.par.FA.decaylength': ('Grid Deformation (GD)', 'Cost function: face angle (FA)', 'real',
        '<tt>1</tt>', '1',
        """Characteristic decay length over which the weight decays from vessel to infinity value.
<i>Not in switches.tex; read by ReadCostFunctionOptionsFA (gdmod_userinput.F90) into decaylength.</i>"""),

    'gd.design.cfv.par.FA.writedata': ('Grid Deformation (GD)', 'Cost function: face angle (FA)', 'integer',
        '<tt>1</tt>', '1',
        """Write out cost function data.
<i>Not in switches.tex; read by ReadCostFunctionOptionsFA (gdmod_userinput.F90) into writedata.</i>"""),

    'gd.design.cfv.par.CA.lambda': ('Grid Deformation (GD)', 'Cost function: cell angle (CA)', 'real',
        '<tt>0</tt>', '0',
        """Cost function scaling constant.
<i>Not in switches.tex; read by ReadCostFunctionOptionsCA (gdmod_userinput.F90) into lambda.</i>"""),

    'gd.design.cfv.par.CA.weightatinf': ('Grid Deformation (GD)', 'Cost function: cell angle (CA)', 'real',
        '<tt>1</tt>', '1',
        """Weight very far way from vessel.
<i>Not in switches.tex; read by ReadCostFunctionOptionsCA (gdmod_userinput.F90) into weightatinf.</i>"""),

    'gd.design.cfv.par.CA.weightatvessel': ('Grid Deformation (GD)', 'Cost function: cell angle (CA)', 'real',
        '<tt>1</tt>', '1',
        """Weight at vessel boundary.
<i>Not in switches.tex; read by ReadCostFunctionOptionsCA (gdmod_userinput.F90) into weightatvessel.</i>"""),

    'gd.design.cfv.par.CA.decaylength': ('Grid Deformation (GD)', 'Cost function: cell angle (CA)', 'real',
        '<tt>1</tt>', '1',
        """Characteristic decay length over which the weight decays from vessel to infinity value.
<i>Not in switches.tex; read by ReadCostFunctionOptionsCA (gdmod_userinput.F90) into decaylength.</i>"""),

    'gd.design.cfv.par.CA.writedata': ('Grid Deformation (GD)', 'Cost function: cell angle (CA)', 'integer',
        '<tt>1</tt>', '1',
        """Write out cost function data for debugging.
<i>Not in switches.tex; read by ReadCostFunctionOptionsCA (gdmod_userinput.F90) into writedata.</i>"""),

    'gd.design.cfv.par.LD.lambda': ('Grid Deformation (GD)', 'Cost function: length distribution (LD)', 'real',
        '<tt>0</tt>', '0',
        """Cost function scaling constant.
<i>Not in switches.tex; read by ReadCostFunctionOptionsLD (gdmod_userinput.F90) into lambda.</i>"""),

    'gd.design.cfv.par.LD.weight.valinf': ('Grid Deformation (GD)', 'Cost function: length distribution (LD)', 'real',
        '<tt>1.0</tt>', '1.0',
        """Weight very far away from the faces and points.
<i>Not in switches.tex; read by ReadCostFunctionOptionsLD (gdmod_userinput.F90) into wtatinf.</i>"""),

    'gd.design.cfv.par.LD.weight.face.val': ('Grid Deformation (GD)', 'Cost function: length distribution (LD)', 'real array',
        'empty', '[]',
        """Weight at faces with specified label.
<i>Not in switches.tex; read by ReadCostFunctionOptionsLD (gdmod_userinput.F90) into wtatface.</i>"""),

    'gd.design.cfv.par.LD.weight.face.d': ('Grid Deformation (GD)', 'Cost function: length distribution (LD)', 'real array',
        'empty', '[]',
        """Characteristic decay length over which the weight decays from vessel to infinity value.
<i>Not in switches.tex; read by ReadCostFunctionOptionsLD (gdmod_userinput.F90) into wtdecaylengthface.</i>"""),

    'gd.design.cfv.par.LD.weight.face.label': ('Grid Deformation (GD)', 'Cost function: length distribution (LD)', 'integer array',
        'empty', '[]',
        """Face label IDs where desired weight is imposed.
<i>Not in switches.tex; read by ReadCostFunctionOptionsLD (gdmod_userinput.F90) into wtfacelabel.</i>"""),

    'gd.design.cfv.par.LD.weight.points.x': ('Grid Deformation (GD)', 'Cost function: length distribution (LD)', 'real array',
        'empty', '[]',
        """X coordinates of additional points of the weight distribution, with their decay length (d) and value (val).
<i>Not in switches.tex; read by ReadCostFunctionOptionsLD (gdmod_userinput.F90) into wtx.</i>"""),

    'gd.design.cfv.par.LD.weight.points.y': ('Grid Deformation (GD)', 'Cost function: length distribution (LD)', 'real array',
        'empty', '[]',
        """Y coordinates of additional points of the weight distribution.
<i>Not in switches.tex; read by ReadCostFunctionOptionsLD (gdmod_userinput.F90) into wty.</i>"""),

    'gd.design.cfv.par.LD.weight.points.val': ('Grid Deformation (GD)', 'Cost function: length distribution (LD)', 'real array',
        'empty', '[]',
        """Weights at the additional points of the weight distribution.
<i>Not in switches.tex; read by ReadCostFunctionOptionsLD (gdmod_userinput.F90) into wtval0.</i>"""),

    'gd.design.cfv.par.LD.weight.points.d': ('Grid Deformation (GD)', 'Cost function: length distribution (LD)', 'real array',
        'empty', '[]',
        """Decay lengths of the additional points of the weight distribution.
<i>Not in switches.tex; read by ReadCostFunctionOptionsLD (gdmod_userinput.F90) into wtd0.</i>"""),

    'gd.design.cfv.par.LD.length.valinf': ('Grid Deformation (GD)', 'Cost function: length distribution (LD)', 'real',
        '<tt>0.01</tt>', '0.01',
        """Desired length very far away from the faces and points.
<i>Not in switches.tex; read by ReadCostFunctionOptionsLD (gdmod_userinput.F90) into l0atinf.</i>"""),

    'gd.design.cfv.par.LD.length.face.val': ('Grid Deformation (GD)', 'Cost function: length distribution (LD)', 'real array',
        'empty', '[]',
        """Desired length at faces with specified label.
<i>Not in switches.tex; read by ReadCostFunctionOptionsLD (gdmod_userinput.F90) into l0atface.</i>"""),

    'gd.design.cfv.par.LD.length.face.d': ('Grid Deformation (GD)', 'Cost function: length distribution (LD)', 'real array',
        'empty', '[]',
        """Characteristic decay length over which the desired length decays from vessel to infinity value.
<i>Not in switches.tex; read by ReadCostFunctionOptionsLD (gdmod_userinput.F90) into l0decaylengthface.</i>"""),

    'gd.design.cfv.par.LD.length.face.label': ('Grid Deformation (GD)', 'Cost function: length distribution (LD)', 'integer array',
        'empty', '[]',
        """Face label IDs where desired length is imposed.
<i>Not in switches.tex; read by ReadCostFunctionOptionsLD (gdmod_userinput.F90) into l0facelabel.</i>"""),

    'gd.design.cfv.par.LD.length.points.x': ('Grid Deformation (GD)', 'Cost function: length distribution (LD)', 'real array',
        'empty', '[]',
        """X coordinates of additional points of the desired length distribution, with their decay length (d) and value (val).
<i>Not in switches.tex; read by ReadCostFunctionOptionsLD (gdmod_userinput.F90) into l0x.</i>"""),

    'gd.design.cfv.par.LD.length.points.y': ('Grid Deformation (GD)', 'Cost function: length distribution (LD)', 'real array',
        'empty', '[]',
        """Y coordinates of additional points of the desired length distribution.
<i>Not in switches.tex; read by ReadCostFunctionOptionsLD (gdmod_userinput.F90) into l0y.</i>"""),

    'gd.design.cfv.par.LD.length.points.val': ('Grid Deformation (GD)', 'Cost function: length distribution (LD)', 'real array',
        'empty', '[]',
        """Desired lengths at the additional points of the desired length distribution.
<i>Not in switches.tex; read by ReadCostFunctionOptionsLD (gdmod_userinput.F90) into l0val0.</i>"""),

    'gd.design.cfv.par.LD.length.points.d': ('Grid Deformation (GD)', 'Cost function: length distribution (LD)', 'real array',
        'empty', '[]',
        """Decay lengths of the additional points of the desired length distribution.
<i>Not in switches.tex; read by ReadCostFunctionOptionsLD (gdmod_userinput.F90) into l0d0.</i>"""),

    'gd.design.cfv.par.LD.writedata': ('Grid Deformation (GD)', 'Cost function: length distribution (LD)', 'integer',
        '<tt>1</tt>', '1',
        """Write out cost function data for debugging.
<i>Not in switches.tex; read by ReadCostFunctionOptionsLD (gdmod_userinput.F90) into writedata.</i>"""),

    'gd.design.cfv.par.PRPB.lambda': ('Grid Deformation (GD)', 'Cost function: psi ratio, psi based (PRPB)', 'real',
        '<tt>0</tt>', '0',
        """Cost function scaling constant.
<i>Not in switches.tex; read by ReadCostFunctionOptionsPRPB (gdmod_userinput.F90) into lambda.</i>"""),

    'gd.design.cfv.par.PRPB.weightatinf': ('Grid Deformation (GD)', 'Cost function: psi ratio, psi based (PRPB)', 'real',
        '<tt>1</tt>', '1',
        """Weight far away from the separatrix.
<i>Not in switches.tex; read by ReadCostFunctionOptionsPRPB (gdmod_userinput.F90) into weightatinf.</i>"""),

    'gd.design.cfv.par.PRPB.weightatsep': ('Grid Deformation (GD)', 'Cost function: psi ratio, psi based (PRPB)', 'real',
        '<tt>1</tt>', '1',
        """Weight at the separatrix (X-point vertices).
<i>Not in switches.tex; read by ReadCostFunctionOptionsPRPB (gdmod_userinput.F90) into weightatsep.</i>"""),

    'gd.design.cfv.par.PRPB.weightdecaylength': ('Grid Deformation (GD)', 'Cost function: psi ratio, psi based (PRPB)', 'real',
        '<tt>0.1</tt>', '0.1',
        """Decay length of the weight from the separatrix to the far value.
<i>Not in switches.tex; read by ReadCostFunctionOptionsPRPB (gdmod_userinput.F90) into weightdecaylength.</i>"""),

    'gd.design.cfv.par.PRPB.biasatinf': ('Grid Deformation (GD)', 'Cost function: psi ratio, psi based (PRPB)', 'real',
        '<tt>1</tt>', '1',
        """Desired bias far away from the separatrix.
<i>Not in switches.tex; read by ReadCostFunctionOptionsPRPB (gdmod_userinput.F90) into biasatinf.</i>"""),

    'gd.design.cfv.par.PRPB.biasatsep': ('Grid Deformation (GD)', 'Cost function: psi ratio, psi based (PRPB)', 'real',
        '<tt>1</tt>', '1',
        """Desired bias at the separatrix (X-point vertices).
<i>Not in switches.tex; read by ReadCostFunctionOptionsPRPB (gdmod_userinput.F90) into biasatsep.</i>"""),

    'gd.design.cfv.par.PRPB.biasdecaylength': ('Grid Deformation (GD)', 'Cost function: psi ratio, psi based (PRPB)', 'real',
        '<tt>0.1</tt>', '0.1',
        """Decay length of the desired bias from the separatrix to the far value.
<i>Not in switches.tex; read by ReadCostFunctionOptionsPRPB (gdmod_userinput.F90) into biasdecaylength.</i>"""),

    'gd.design.cfv.par.PRPB.writedata': ('Grid Deformation (GD)', 'Cost function: psi ratio, psi based (PRPB)', 'integer',
        '<tt>1</tt>', '1',
        """Write out cost function data.
<i>Not in switches.tex; read by ReadCostFunctionOptionsPRPB (gdmod_userinput.F90) into writedata.</i>"""),

    'gd.design.cfv.par.RT.lambda': ('Grid Deformation (GD)', 'Cost function: regularization term (RT)', 'real',
        '<tt>0</tt>', '0',
        """Cost function scaling constant.
<i>Not in switches.tex; read by ReadCostFunctionOptionsRT (gdmod_userinput.F90) into lambda.</i>"""),

    'gd.design.cfv.par.RT.d0': ('Grid Deformation (GD)', 'Cost function: regularization term (RT)', 'real',
        '<tt>1.0</tt>', '1.0',
        """Length scale.
<i>Not in switches.tex; read by ReadCostFunctionOptionsRT (gdmod_userinput.F90) into d0.</i>"""),

    'gd.design.ec.boundaryfunctions': ('Grid Deformation (GD)', 'Constraints', 'integer',
        '<tt>1</tt>', '1',
        """Impose boundary functions.
<i>Not in switches.tex; read by ReadConstraintOptions (gdmod_userinput.F90) into boundaryfunctions.</i>"""),

    'gd.design.ec.fluxfunction': ('Grid Deformation (GD)', 'Constraints', 'integer',
        '<tt>1</tt>', '1',
        """Impose constraints on flux.
<i>Not in switches.tex; read by ReadConstraintOptions (gdmod_userinput.F90) into fluxfunction.</i>"""),

    'gd.design.ec.xpoints': ('Grid Deformation (GD)', 'Constraints', 'integer',
        '<tt>1</tt>', '1',
        """Impose x-point location.
<i>Not in switches.tex; read by ReadConstraintOptions (gdmod_userinput.F90) into xpoints.</i>"""),

    'gd.design.ec.edgelengths': ('Grid Deformation (GD)', 'Constraints', 'integer',
        '<tt>0</tt>', '0',
        """Impose edge length cons.
<i>Not in switches.tex; read by ReadConstraintOptions (gdmod_userinput.F90) into edgelengths.</i>"""),

    'gd.design.ec.orthogonality': ('Grid Deformation (GD)', 'Constraints', 'integer',
        '<tt>1</tt>', '1',
        """Impose orthogonality constraints if 1 (per type of constraint, a field to indicate if the constraint should be imposed).
<i>Not in switches.tex; read by ReadConstraintOptions (gdmod_userinput.F90) into orthogonality.</i>"""),

    'gd.design.ec.fixedfluxvalues': ('Grid Deformation (GD)', 'Constraints', 'integer',
        '<tt>1</tt>', '1',
        """Impose fixed flux value constraints if 1 (per type of constraint, a field to indicate if the constraint should be imposed).
<i>Not in switches.tex; read by ReadConstraintOptions (gdmod_userinput.F90) into fixedfluxvalues.</i>"""),

    'gd.design.inec.linefolding': ('Grid Deformation (GD)', 'Constraints', 'integer',
        '<tt>0</tt>', '0',
        """Prevent flux line folding.
<i>Not in switches.tex; read by ReadConstraintOptions (gdmod_userinput.F90) into linefolding.</i>"""),

    'gd.design.inec.invessel': ('Grid Deformation (GD)', 'Constraints', 'integer',
        '<tt>0</tt>', '0',
        """Prevent vertices from moving out of the vessel structure.
<i>Not in switches.tex; read by ReadConstraintOptions (gdmod_userinput.F90) into invessel.</i>"""),

    'gd.design.ec.writedata': ('Grid Deformation (GD)', 'Constraints', 'integer',
        '<tt>1</tt>', '1',
        """Write out constraint data if 1 (gdmod_constraints.F90).
<i>Not in switches.tex; read by ReadConstraintOptions (gdmod_userinput.F90) into writedata.</i>"""),

    'gd.design.ec.par.boundaryfunctions.shapemeth': ('Grid Deformation (GD)', 'Constraint: boundary functions', 'string',
        '<tt>polygon</tt>', 'polygon',
        """Type of boundary function to be used.
<i>Not in switches.tex; read by ReadBoundaryFunctionConOptions (gdmod_userinput.F90) into type.</i>"""),

    'gd.design.ec.par.boundaryfunctions.psitol': ('Grid Deformation (GD)', 'Constraint: boundary functions', 'real',
        '<tt>0</tt>', '0',
        """Tolerance on psi values to include (only for some options)
<i>Not in switches.tex; read by ReadBoundaryFunctionConOptions (gdmod_userinput.F90) into psitol.</i>"""),

    'gd.design.ec.par.fluxfunction.fixfluxalignedtargets': ('Grid Deformation (GD)', 'Constraint: flux function', 'integer',
        '<tt>1</tt>', '1',
        """Fix flux values of target plate corners?
<i>Not in switches.tex; read by ReadFluxFunctionConOptions (gdmod_userinput.F90) into fixfluxalignedtargets.</i>"""),

    'gd.design.ec.par.fluxfunction.fixfarvesselflux': ('Grid Deformation (GD)', 'Constraint: flux function', 'integer',
        '<tt>1</tt>', '1',
        """Fix flux values of nodes on far vessel parts that have no vertex ID?
<i>Not in switches.tex; read by ReadFluxFunctionConOptions (gdmod_userinput.F90) into fixfarvesselflux.</i>"""),

    'gd.design.ec.par.fluxfunction.fixtargetflux': ('Grid Deformation (GD)', 'Constraint: flux function', 'integer',
        '<tt>1</tt>', '1',
        """Fix flux values of target vessel nodes that have no vertex ID?
<i>Not in switches.tex; read by ReadFluxFunctionConOptions (gdmod_userinput.F90) into fixtargetflux.</i>"""),

    'gd.design.ec.par.fluxfunction.fixallvesselvertices': ('Grid Deformation (GD)', 'Constraint: flux function', 'integer',
        '<tt>1</tt>', '1',
        """Fix all target and vessel boundary vertices if 1 (gdmod_constraints.F90).
<i>Not in switches.tex; read by ReadFluxFunctionConOptions (gdmod_userinput.F90) into fixallvesselvertices.</i>"""),

    'gd.design.ec.par.fluxfunction.tangencypointtreatment': ('Grid Deformation (GD)', 'Constraint: flux function', 'string',
        '<tt>tangencypoint</tt>', 'tangencypoint',
        """Treatment of tangency points: 'tangencypoint' imposes tangency point constraints, 'align' or 'noconstraint' (gdmod_constraints.F90).
<i>Not in switches.tex; read by ReadFluxFunctionConOptions (gdmod_userinput.F90) into tangencypointtreatment.</i>"""),

    'gd.design.ec.par.fluxfunction.doboxoverride': ('Grid Deformation (GD)', 'Constraint: flux function', 'integer',
        '<tt>0</tt>', '0',
        """Apply flux function constraints anyway inside a certain box, overriding possible prior exclusion.
<i>Not in switches.tex; read by ReadFluxFunctionConOptions (gdmod_userinput.F90) into doboxoverride.</i>"""),

    'gd.design.ec.par.fluxfunction.includeboxx': ('Grid Deformation (GD)', 'Constraint: flux function', 'real matrix',
        'empty', '[]',
        """Coordinates of the box(es)
<i>Not in switches.tex; read by ReadFluxFunctionConOptions (gdmod_userinput.F90) into includeboxx.</i>"""),

    'gd.design.ec.par.fluxfunction.includeboxy': ('Grid Deformation (GD)', 'Constraint: flux function', 'real matrix',
        'empty', '[]',
        """Coordinates of the box(es)
<i>Not in switches.tex; read by ReadFluxFunctionConOptions (gdmod_userinput.F90) into includeboxy.</i>"""),

    'gd.design.ec.par.xpoints.meth': ('Grid Deformation (GD)', 'Constraint: X-points', 'string',
        '<tt>loc</tt>', 'loc',
        """Can be 'loc' or 'grad'. If set to 'loc', the X-point(s) will be constrained to their initial coordinates. If set to 'grad', gradient = 0 constraints are imposed and the X-point can move.
<i>Not in switches.tex; read by ReadXPointConOptions (gdmod_userinput.F90) into meth.</i>"""),

    'gd.design.ec.par.orthogonality.includecutcellvert': ('Grid Deformation (GD)', 'Constraint: orthogonality', 'integer (0 or 1)',
        '<tt>0</tt>', '0',
        """Include cut cell vertices (zero ID, on boundary) for orthogonality constraints?
<i>Not in switches.tex; read by ReadOrthogonalityConOptions (gdmod_userinput.F90) into includecutcellvert.</i>"""),

    'gd.design.ec.par.orthogonality.includecorevert': ('Grid Deformation (GD)', 'Constraint: orthogonality', 'integer (0 or 1)',
        '<tt>1</tt>', '1',
        """Include core vertices (vertices that lie on closed flux surfaces)
<i>Not in switches.tex; read by ReadOrthogonalityConOptions (gdmod_userinput.F90) into includecorevert.</i>"""),

    'gd.design.ec.par.orthogonality.checkperp': ('Grid Deformation (GD)', 'Constraint: orthogonality', 'integer',
        '<tt>0</tt>', '0',
        """Check if edges are perpendicular?
<i>Not in switches.tex; read by ReadOrthogonalityConOptions (gdmod_userinput.F90) into checkperp.</i>"""),

    'gd.design.ec.par.orthogonality.epsperp': ('Grid Deformation (GD)', 'Constraint: orthogonality', 'real',
        '<tt>0.2</tt>', '0.2',
        """Tolerance on dot product.
<i>Not in switches.tex; read by ReadOrthogonalityConOptions (gdmod_userinput.F90) into epsperp.</i>"""),

    'gd.design.ec.par.orthogonality.includeboxx': ('Grid Deformation (GD)', 'Constraint: orthogonality', 'real matrix',
        'empty', '[]',
        """Boxes for edge inclusion.
<i>Not in switches.tex; read by ReadOrthogonalityConOptions (gdmod_userinput.F90) into includeboxx.</i>"""),

    'gd.design.ec.par.orthogonality.includeboxy': ('Grid Deformation (GD)', 'Constraint: orthogonality', 'real matrix',
        'empty', '[]',
        """Boxes for edge inclusion.
<i>Not in switches.tex; read by ReadOrthogonalityConOptions (gdmod_userinput.F90) into includeboxy.</i>"""),

    'gd.design.ec.par.orthogonality.excludeboxx': ('Grid Deformation (GD)', 'Constraint: orthogonality', 'real matrix',
        'empty', '[]',
        """Boxes for edge exclusion (applied after inclusion)
<i>Not in switches.tex; read by ReadOrthogonalityConOptions (gdmod_userinput.F90) into excludeboxx.</i>"""),

    'gd.design.ec.par.orthogonality.excludeboxy': ('Grid Deformation (GD)', 'Constraint: orthogonality', 'real matrix',
        'empty', '[]',
        """Boxes for edge exclusion (applied after inclusion)
<i>Not in switches.tex; read by ReadOrthogonalityConOptions (gdmod_userinput.F90) into excludeboxy.</i>"""),

    'gd.design.ec.par.edgelengths.dovesseledges': ('Grid Deformation (GD)', 'Constraint: edge lengths', 'integer',
        '<tt>1</tt>', '1',
        """Set length for vessel edges?
<i>Not in switches.tex; read by ReadEdgelengthsConOptions (gdmod_userinput.F90) into dovesseledges.</i>"""),

    'gd.design.ec.par.edgelengths.doxpointedges': ('Grid Deformation (GD)', 'Constraint: edge lengths', 'integer',
        '<tt>0</tt>', '0',
        """Set length for x-point edges?
<i>Not in switches.tex; read by ReadEdgelengthsConOptions (gdmod_userinput.F90) into doxpointedges.</i>"""),

    'gd.design.ec.par.edgelengths.doTP': ('Grid Deformation (GD)', 'Constraint: edge lengths', 'integer',
        '<tt>1</tt>', '1',
        """Consider target plates?
<i>Not in switches.tex; read by ReadEdgelengthsConOptions (gdmod_userinput.F90) into dotp.</i>"""),

    'gd.design.ec.par.edgelengths.doWG': ('Grid Deformation (GD)', 'Constraint: edge lengths', 'integer',
        '<tt>0</tt>', '0',
        """Do wide grid vessel segments?
<i>Not in switches.tex; read by ReadEdgelengthsConOptions (gdmod_userinput.F90) into dowg.</i>"""),

    'gd.design.ec.par.edgelengths.edgedistvessel': ('Grid Deformation (GD)', 'Constraint: edge lengths', 'real',
        '<tt>1e-3</tt>', '1e-3',
        """Desired distance.
<i>Not in switches.tex; read by ReadEdgelengthsConOptions (gdmod_userinput.F90) into edgedistvessel.</i>"""),

    'gd.design.ec.par.edgelengths.edgedistxpoint': ('Grid Deformation (GD)', 'Constraint: edge lengths', 'real',
        '<tt>1e-3</tt>', '1e-3',
        """Desired distance.
<i>Not in switches.tex; read by ReadEdgelengthsConOptions (gdmod_userinput.F90) into edgedistxpoint.</i>"""),

    'gd.design.ec.par.edgelengths.usegoatdata': ('Grid Deformation (GD)', 'Constraint: edge lengths', 'integer (0 or 1)',
        '<tt>1</tt>', '1',
        """Constrain the lengths of the boundary layer edges of a grid generated by GOAT, if the grid has the GOAT grid generation data (gdmod_constraints.F90).
<i>Not in switches.tex; read by ReadEdgelengthsConOptions (gdmod_userinput.F90) into usegoatdata.</i>"""),

    'gd.design.ec.par.edgelengths.useoriginallength': ('Grid Deformation (GD)', 'Constraint: edge lengths', 'integer (0 or 1)',
        '<tt>1</tt>', '1',
        """Keep the current lengths of the GOAT boundary layer edges. If 0, the lengths of edgedistgoat are imposed (gdmod_constraints.F90).
<i>Not in switches.tex; read by ReadEdgelengthsConOptions (gdmod_userinput.F90) into useoriginallength.</i>"""),

    'gd.design.ec.par.edgelengths.edgedistgoat': ('Grid Deformation (GD)', 'Constraint: edge lengths', 'real array',
        'empty', '[]',
        """Lengths of the GOAT boundary layer edges per boundary layer index if useoriginallength is 0. Edges of larger indices are not constrained (gdmod_constraints.F90).
<i>Not in switches.tex; read by ReadEdgelengthsConOptions (gdmod_userinput.F90) into edgedistgoat.</i>"""),

    'gd.design.ec.par.fixedfluxvalues.fixcoreflux': ('Grid Deformation (GD)', 'Constraint: fixed flux values', 'integer (0 or 1)',
        '<tt>1</tt>', '1',
        """Fix flux value of core boundary flux surface.
<i>Not in switches.tex; read by ReadFixedFluxvaluesConOptions (gdmod_userinput.F90) into fixcoreflux.</i>"""),

    'gd.design.ec.par.fixedfluxvalues.fixouterflux': ('Grid Deformation (GD)', 'Constraint: fixed flux values', 'integer (0 or 1)',
        '<tt>1</tt>', '1',
        """Fix flux value of the outer boundary flux surface, similar to fixcoreflux.
<i>Not in switches.tex; read by ReadFixedFluxvaluesConOptions (gdmod_userinput.F90) into fixouterflux.</i>"""),

    'gd.design.ec.par.fixedfluxvalues.fixtpflux': ('Grid Deformation (GD)', 'Constraint: fixed flux values', 'integer (0 or 1)',
        '<tt>1</tt>', '1',
        """Fix flux values of flux surfaces that are near a tangency point (or near points that only have a zero flux ID)
<i>Not in switches.tex; read by ReadFixedFluxvaluesConOptions (gdmod_userinput.F90) into fixtpflux.</i>"""),

    'gd.design.ec.par.fixedfluxvalues.fixcorefluxmeth': ('Grid Deformation (GD)', 'Constraint: fixed flux values', 'string',
        '<tt>auto</tt>', 'auto',
        """Method to fix (either 'auto' or 'manual')
<i>Not in switches.tex; read by ReadFixedFluxvaluesConOptions (gdmod_userinput.F90) into fixcorefluxmeth.</i>"""),

    'gd.design.ec.par.fixedfluxvalues.fixouterfluxmeth': ('Grid Deformation (GD)', 'Constraint: fixed flux values', 'string',
        '<tt>auto</tt>', 'auto',
        """Method to fix the outer flux (either 'auto' or 'manual'), similar to fixcorefluxmeth.
<i>Not in switches.tex; read by ReadFixedFluxvaluesConOptions (gdmod_userinput.F90) into fixouterfluxmeth.</i>"""),

    'gd.design.ec.par.fixedfluxvalues.corefluxval': ('Grid Deformation (GD)', 'Constraint: fixed flux values', 'real array',
        'empty', '[]',
        """Value(s) at which to fix the core flux value in the case of the 'manual' method outer flux: similar to core flux.
<i>Not in switches.tex; read by ReadFixedFluxvaluesConOptions (gdmod_userinput.F90) into corefluxval.</i>"""),

    'gd.design.ec.par.fixedfluxvalues.outerfluxval': ('Grid Deformation (GD)', 'Constraint: fixed flux values', 'real array',
        'empty', '[]',
        """Value(s) at which to fix the outer flux value in the case of the 'manual' method, similar to corefluxval.
<i>Not in switches.tex; read by ReadFixedFluxvaluesConOptions (gdmod_userinput.F90) into outerfluxval.</i>"""),

    'gd.design.inec.par.linefolding.poloidal': ('Grid Deformation (GD)', 'Constraint: line folding', 'integer (0 or 1)',
        '<tt>1</tt>', '1',
        """Prevent poloidal line folding.
<i>Not in switches.tex; read by ReadLinefoldingConOptions (gdmod_userinput.F90) into poloidal.</i>"""),

    'gd.design.inec.par.linefolding.radial': ('Grid Deformation (GD)', 'Constraint: line folding', 'integer (0 or 1)',
        '<tt>1</tt>', '1',
        """Prevent radial linefolding.
<i>Not in switches.tex; read by ReadLinefoldingConOptions (gdmod_userinput.F90) into radial.</i>"""),

    'gd.design.inec.par.linefolding.vessel': ('Grid Deformation (GD)', 'Constraint: line folding', 'integer (0 or 1)',
        '<tt>1</tt>', '1',
        """Prevent linefolding for edges on vessel.
<i>Not in switches.tex; read by ReadLinefoldingConOptions (gdmod_userinput.F90) into vessel.</i>"""),

    'gd.design.inec.par.linefolding.smallnumber': ('Grid Deformation (GD)', 'Constraint: line folding', 'real',
        '<tt>1e-6</tt>', '1e-6',
        """Tolerance of the line folding constraints (gdmod_constraints.F90).
<i>Not in switches.tex; read by ReadLinefoldingConOptions (gdmod_userinput.F90) into smallnumber.</i>"""),

    'gd.design.inec.par.linefolding.fieldtol': ('Grid Deformation (GD)', 'Constraint: line folding', 'real',
        '<tt>1e-10</tt>', '1e-10',
        """Tolerance on field vector magnitude.
<i>Not in switches.tex; read by ReadLinefoldingConOptions (gdmod_userinput.F90) into fieldtol.</i>"""),

    'gd.design.writedata': ('Grid Deformation (GD)', 'Design', 'integer',
        '<tt>1</tt>', '1',
        """Write out design data if 1 (gdmod_optimizationengine.F90).
<i>Not in switches.tex; read by ReadDesignOptions (gdmod_userinput.F90) into writedata.</i>"""),

    'gd.opt.num.itmax': ('Grid Deformation (GD)', 'Optimization numerics', 'integer',
        '<tt>5</tt>', '5',
        """Maximum number of iterations.
<i>Not in switches.tex; read by ReadNumOptions (optmod_numerics.F90) into maxit.</i>"""),

    'gd.opt.num.verbosity': ('Grid Deformation (GD)', 'Optimization numerics', 'integer',
        '<tt>1</tt>', '1',
        """Verbosity level of printing.
<i>Not in switches.tex; read by ReadNumOptions (optmod_numerics.F90) into verbosity.</i>"""),

    'gd.opt.num.tol': ('Grid Deformation (GD)', 'Optimization numerics', 'real',
        '<tt>1e-6</tt>', '1e-6',
        """Tolerance to which the solver has to solve.
<i>Not in switches.tex; read by ReadNumOptions (optmod_numerics.F90) into tol.</i>"""),

    'gd.opt.num.useproblemrelaxation': ('Grid Deformation (GD)', 'Optimization numerics', 'integer (0 or 1)',
        '<tt>0</tt>', '0',
        """Use problem-specific KKT relaxation routine.
<i>Not in switches.tex; read by ReadNumKKTOptions (optmod_numerics.F90) into useproblemrelaxation.</i>"""),

    'gd.opt.num.rxf': ('Grid Deformation (GD)', 'Optimization numerics', 'real',
        '<tt>1e0</tt>', '1e0',
        """Relaxation factor on the cost function hessian (sum(abs(hessJ,2))*unity matrix*rxf is added). Higher rxf -&gt; more relaxation -&gt; (normally) better convergence. Set to zero for no relaxation.
<i>Not in switches.tex; read by ReadNumKKTOptions (optmod_numerics.F90) into rxf.</i>"""),

    'gd.opt.num.rxfdec': ('Grid Deformation (GD)', 'Optimization numerics', 'real',
        '<tt>0.98</tt>', '0.98',
        """Relaxation reduction factor per iteration, i.e. the next iteration, rxf_new = rxf_old*rxfdec. Set to one for constant relaxation factor. Set smaller to one to reduce relaxation factor (0.98 works good in most cases)
<i>Not in switches.tex; read by ReadNumKKTOptions (optmod_numerics.F90) into rxfdec.</i>"""),

    'gd.opt.num.rxfmin': ('Grid Deformation (GD)', 'Optimization numerics', 'real',
        '<tt>2e-2</tt>', '2e-2',
        """Minimal value of relaxation factor.
<i>Not in switches.tex; read by ReadNumKKTOptions (optmod_numerics.F90) into rxfmin.</i>"""),

    'gd.opt.num.rxfdesign': ('Grid Deformation (GD)', 'Optimization numerics', 'real',
        '<tt>1</tt>', '1',
        """Relaxation factor on the design update. Rescales the design update as x_new = x_old + rxfdesign*delta x. smaller values -&gt; slower convergence, yet more stable. Set to one for no relaxation.
<i>Not in switches.tex; read by ReadNumKKTOptions (optmod_numerics.F90) into rxfdesign.</i>"""),

    'gd.opt.num.checkoutputfile': ('Grid Deformation (GD)', 'Optimization numerics', 'string',
        '<tt>FDchecker</tt>', 'FDchecker',
        """Output file where to write results (is appended with .dat file and with _cfv, _eqcon, _ineqcon resp.)
<i>Not in switches.tex; read by ReadNumKKTOptions (optmod_numerics.F90) into checkoutputfile.</i>"""),

    'gd.opt.num.checkcfvgradient': ('Grid Deformation (GD)', 'Optimization numerics', 'integer (0 or 1)',
        '<tt>0</tt>', '0',
        """Do FD checks on gradient and hessian.
<i>Not in switches.tex; read by ReadNumKKTOptions (optmod_numerics.F90) into checkcfvgradient.</i>"""),

    'gd.opt.num.checkeqcongradient': ('Grid Deformation (GD)', 'Optimization numerics', 'integer (0 or 1)',
        '<tt>0</tt>', '0',
        """Do FD checks on gradient and hessian.
<i>Not in switches.tex; read by ReadNumKKTOptions (optmod_numerics.F90) into checkeqcongradient.</i>"""),

    'gd.opt.num.checkineqcongradient': ('Grid Deformation (GD)', 'Optimization numerics', 'integer (0 or 1)',
        '<tt>0</tt>', '0',
        """Do FD checks on gradient and hessian.
<i>Not in switches.tex; read by ReadNumKKTOptions (optmod_numerics.F90) into checkineqcongradient.</i>"""),

    'gd.opt.num.checklaggradient': ('Grid Deformation (GD)', 'Optimization numerics', 'integer (0 or 1)',
        '<tt>0</tt>', '0',
        """Do FD checks on gradient and hessian.
<i>Not in switches.tex; read by ReadNumKKTOptions (optmod_numerics.F90) into checklaggradient.</i>"""),

    'gd.opt.num.checkcfvhessian': ('Grid Deformation (GD)', 'Optimization numerics', 'integer (0 or 1)',
        '<tt>0</tt>', '0',
        """Do FD checks on gradient and hessian.
<i>Not in switches.tex; read by ReadNumKKTOptions (optmod_numerics.F90) into checkcfvhessian.</i>"""),

    'gd.opt.num.checkeqconhessian': ('Grid Deformation (GD)', 'Optimization numerics', 'integer (0 or 1)',
        '<tt>0</tt>', '0',
        """Do FD checks on gradient and hessian.
<i>Not in switches.tex; read by ReadNumKKTOptions (optmod_numerics.F90) into checkeqconhessian.</i>"""),

    'gd.opt.num.checkineqconhessian': ('Grid Deformation (GD)', 'Optimization numerics', 'integer (0 or 1)',
        '<tt>0</tt>', '0',
        """Do FD checks on gradient and hessian.
<i>Not in switches.tex; read by ReadNumKKTOptions (optmod_numerics.F90) into checkineqconhessian.</i>"""),

    'gd.opt.num.checklaghessian': ('Grid Deformation (GD)', 'Optimization numerics', 'integer (0 or 1)',
        '<tt>0</tt>', '0',
        """Do FD checks on gradient and hessian.
<i>Not in switches.tex; read by ReadNumKKTOptions (optmod_numerics.F90) into checklaghessian.</i>"""),

    'gd.opt.num.checkcfvvars': ('Grid Deformation (GD)', 'Optimization numerics', 'integer array',
        'empty', '[]',
        """Variable IDs to check with FD.
<i>Not in switches.tex; read by ReadNumKKTOptions (optmod_numerics.F90) into checkcfvvars.</i>"""),

    'gd.opt.num.checkeqconvars': ('Grid Deformation (GD)', 'Optimization numerics', 'integer array',
        'empty', '[]',
        """Variable IDs to check with FD.
<i>Not in switches.tex; read by ReadNumKKTOptions (optmod_numerics.F90) into checkeqconvars.</i>"""),

    'gd.opt.num.checkineqconvars': ('Grid Deformation (GD)', 'Optimization numerics', 'integer array',
        'empty', '[]',
        """Variable IDs to check with FD.
<i>Not in switches.tex; read by ReadNumKKTOptions (optmod_numerics.F90) into checkineqconvars.</i>"""),

    'gd.opt.num.checkeqconeqs': ('Grid Deformation (GD)', 'Optimization numerics', 'integer array',
        'empty', '[]',
        """Equation IDs to check with FD (only for eqcon, ineqcon)
<i>Not in switches.tex; read by ReadNumKKTOptions (optmod_numerics.F90) into checkeqconeqs.</i>"""),

    'gd.opt.num.checkineqconeqs': ('Grid Deformation (GD)', 'Optimization numerics', 'integer array',
        'empty', '[]',
        """Equation IDs to check with FD (only for eqcon, ineqcon)
<i>Not in switches.tex; read by ReadNumKKTOptions (optmod_numerics.F90) into checkineqconeqs.</i>"""),

    'gd.opt.num.checklagvars': ('Grid Deformation (GD)', 'Optimization numerics', 'integer array',
        'empty', '[]',
        """Variable IDs to check with FD.
<i>Not in switches.tex; read by ReadNumKKTOptions (optmod_numerics.F90) into checklagvars.</i>"""),

    'gd.opt.num.FDsteps': ('Grid Deformation (GD)', 'Optimization numerics', 'real array',
        'empty', '[]',
        """Step sizes (absolute) for FD.
<i>Not in switches.tex; read by ReadNumKKTOptions (optmod_numerics.F90) into fdsteps.</i>"""),

    'gd.opt.num.ls.type': ('Grid Deformation (GD)', 'Optimization: line search', 'string',
        '<tt>backtracking_soc</tt>', 'backtracking_soc',
        """Type of linesearch, e.g. 'wolfe' or 'backtracking'.
<i>Not in switches.tex; read by ReadNumLSOptions (optmod_numerics.F90) into type.</i>"""),

    'gd.opt.num.ls.meritfunction': ('Grid Deformation (GD)', 'Optimization: line search', 'string',
        '<tt>l1</tt>', 'l1',
        """Type of merit function to use, e.g. 'l1'.
<i>Not in switches.tex; read by ReadNumLSOptions (optmod_numerics.F90) into meritfunction.</i>"""),

    'gd.opt.num.ls.dolinesearch': ('Grid Deformation (GD)', 'Optimization: line search', 'integer (0 or 1)',
        '<tt>1</tt>', '1',
        """Logical to decide whether to do a linesearch.
<i>Not in switches.tex; read by ReadNumLSOptions (optmod_numerics.F90) into dolinesearch.</i>"""),

    'gd.opt.num.ls.itmax': ('Grid Deformation (GD)', 'Optimization: line search', 'integer',
        '<tt>8</tt>', '8',
        """Maximal number of linesearch iterations.
<i>Not in switches.tex; read by ReadNumLSOptions (optmod_numerics.F90) into maxit.</i>"""),

    'gd.opt.num.ls.verbosity': ('Grid Deformation (GD)', 'Optimization: line search', 'integer',
        '<tt>1</tt>', '1',
        """Verbosity level of printing.
<i>Not in switches.tex; read by ReadNumLSOptions (optmod_numerics.F90) into verbosity.</i>"""),

    'gd.opt.num.ls.dec': ('Grid Deformation (GD)', 'Optimization: line search', 'real',
        '<tt>0.5</tt>', '0.5',
        """Decrease factor if cost function reduction is insufficient.
<i>Not in switches.tex; read by ReadNumLSOptions (optmod_numerics.F90) into dec.</i>"""),

    'gd.opt.num.ls.inc': ('Grid Deformation (GD)', 'Optimization: line search', 'real',
        '<tt>2</tt>', '2',
        """Increase factor if gradient condition is insufficient.
<i>Not in switches.tex; read by ReadNumLSOptions (optmod_numerics.F90) into inc.</i>"""),

    'gd.opt.num.ls.c1': ('Grid Deformation (GD)', 'Optimization: line search', 'real',
        '<tt>1e-4</tt>', '1e-4',
        """Constant for first condition.
<i>Not in switches.tex; read by ReadNumLSOptions (optmod_numerics.F90) into c1.</i>"""),

    'gd.opt.num.ls.c2': ('Grid Deformation (GD)', 'Optimization: line search', 'real',
        '<tt>0.9</tt>', '0.9',
        """Constant for second condition.
<i>Not in switches.tex; read by ReadNumLSOptions (optmod_numerics.F90) into c2.</i>"""),

    'gd.opt.num.ls.mf.delta': ('Grid Deformation (GD)', 'Optimization: line search', 'real',
        '<tt>1e-4</tt>', '1e-4',
        """Constant for merit function.
<i>Not in switches.tex; read by ReadNumLSOptions (optmod_numerics.F90) into mfdelta.</i>"""),

    'gd.opt.num.ls.mf.penfactol': ('Grid Deformation (GD)', 'Optimization: line search', 'real',
        '<tt>1e-12</tt>', '1e-12',
        """Tolerance under which the default penalization factor becomes active for the merit function.
<i>Not in switches.tex; read by ReadNumLSOptions (optmod_numerics.F90) into mfpenfactol.</i>"""),

    'gd.opt.num.ls.mf.penfacdef': ('Grid Deformation (GD)', 'Optimization: line search', 'real',
        '<tt>1</tt>', '1',
        """Default penalization factor, used in initial iterate.
<i>Not in switches.tex; read by ReadNumLSOptions (optmod_numerics.F90) into mfpenfacdef.</i>"""),

    'gd.opt.num.ncp.ncpfun': ('Grid Deformation (GD)', 'Optimization: NCP function', 'string',
        '<tt>max</tt>', 'max',
        """Nonlinear complementarity problem function: 'max', 'FB' (Fisher-Burmeister) or 'FBsmooth'.
<i>Not in switches.tex; read by ReadNumNCPOptions (optmod_numerics.F90) into ncpfun.</i>"""),

    'gd.opt.num.ncp.alpha': ('Grid Deformation (GD)', 'Optimization: NCP function', 'real',
        '<tt>1</tt>', '1',
        """Numerical parameter of the 'max' and 'FBsmooth' NCP functions.
<i>Not in switches.tex; read by ReadNumNCPOptions (optmod_numerics.F90) into alpha.</i>"""),

    'gd.opt.ls.solvername': ('Grid Deformation (GD)', 'Optimization: linear solver', 'string',
        '<tt>umfpack</tt>', 'umfpack',
        """Name of the solver to be used (lowercase), e.g. 'mumps', 'umfpack', 'lapack'.
<i>Not in switches.tex; read by ReadDLinearSolverOptions (mod_linearsolverinterface.F90) into solvername.</i>"""),

    'gd.opt.ls.verbosity': ('Grid Deformation (GD)', 'Optimization: linear solver', 'integer',
        '<tt>1</tt>', '1',
        """Level of output printing. Default is 1 (errors), higher than one prints out additional debugging and performance information, if available. Zero suppresses nearly all output and should not be used.
<i>Not in switches.tex; read by ReadDLinearSolverOptions (mod_linearsolverinterface.F90) into verbosity.</i>"""),

    'ga.plt': ('Grid Adaptation (GA)', 'General', 'integer (0 or 1)',
        '<tt>0</tt>', '0',
        """Enable general plotting."""),

    'ga.plt_qm': ('Grid Adaptation (GA)', 'General', 'integer (0 or 1)',
        '<tt>0</tt>', '0',
        """Enable plotting of quality metrics."""),

    'ga.meth': ('Grid Adaptation (GA)', 'General', 'string',
        "<tt>'simple'</tt>", 'simple',
        """Used method: <tt>'simple'</tt> adapts the grid based on grid metrics; <tt>'aposteriori'</tt> uses plasma state information."""),

    'ga.rem_small_trias': ('Grid Adaptation (GA)', 'Operations: small and stacked triangles', 'integer (0 or 1)',
        '<tt>0</tt>', '0',
        """Remove small triangles."""),

    'ga.cut_off_pol': ('Grid Adaptation (GA)', 'Operations: small and stacked triangles', 'real',
        '<tt>0.3</tt>', '0.3',
        """Threshold for small triangles' poloidal height with respect to the poloidal neighbor."""),

    'ga.cut_off_surf': ('Grid Adaptation (GA)', 'Operations: small and stacked triangles', 'real',
        '<tt>0.05</tt>', '0.05',
        """Threshold for small triangles on the surface area with respect to the surface area of its neighbors."""),

    'ga.stacked_trias': ('Grid Adaptation (GA)', 'Operations: small and stacked triangles', 'integer (0 or 1)',
        '<tt>0</tt>', '0',
        """Apply transformation to stacked triangles."""),

    'ga.stacked_trias_checkAR': ('Grid Adaptation (GA)', 'Operations: small and stacked triangles', 'integer (0 or 1)',
        '<tt>0</tt>', '0',
        """Select triangles based on their aspect ratio."""),

    'ga.stacked_trias_maxAR': ('Grid Adaptation (GA)', 'Operations: small and stacked triangles', 'real',
        '<tt>10</tt>', '10',
        """Maximal aspect ratio of a triangle in the stacked triangle transformation."""),

    'ga.merge_stacked_trias': ('Grid Adaptation (GA)', 'Operations: small and stacked triangles', 'integer (0 or 1)',
        '<tt>0</tt>', '0',
        """Apply merging of stacked triangles which are too skewed."""),

    'ga.merge_stacked_trias_angle_threshold': ('Grid Adaptation (GA)', 'Operations: small and stacked triangles', 'real',
        '<tt>5</tt>', '5',
        """Threshold angle (in degrees) of a stacked triangle to merge it."""),

    'ga.merge_trap_into_stacked': ('Grid Adaptation (GA)', 'Operations: small and stacked triangles', 'integer (0 or 1)',
        '<tt>1</tt>', '1',
        """Allow merging a trapezoid into a group of stacked triangles."""),

    'ga.stacked_to_cutcell': ('Grid Adaptation (GA)', 'Operations: small and stacked triangles', 'integer (0 or 1)',
        '<tt>0</tt>', '0',
        """Apply transformation from stacked triangles to cutcell."""),

    'ga.stacked_to_cutcell_nonuniform': ('Grid Adaptation (GA)', 'Operations: small and stacked triangles', 'integer (0 or 1)',
        '<tt>1</tt>', '1',
        """Transform to cutcell based on the face length of the aligned faces of the triangles."""),

    'ga.splitting': ('Grid Adaptation (GA)', 'Operations: splitting and merging', 'integer array',
        '<tt>[0]</tt>', '[0]',
        """Apply splitting of cells (array of switches, one per splitting pass)."""),

    'ga.merging': ('Grid Adaptation (GA)', 'Operations: splitting and merging', 'integer array',
        '<tt>[0]</tt>', '[0]',
        """Apply merging of cells (array of switches, one per merging pass)."""),

    'ga.pents_to_tria': ('Grid Adaptation (GA)', 'Operations: splitting and merging', 'integer (0 or 1)',
        '<tt>0</tt>', '0',
        """Transform all remaining pentagons into triangles."""),

    'ga.h_rad_threshold': ('Grid Adaptation (GA)', 'Operations: splitting and merging', 'real',
        '<tt>0.01</tt>', '0.01',
        """Threshold of radial width of a cell during merging; only smaller cells are considered."""),

    'ga.h_rad_core_threshold': ('Grid Adaptation (GA)', 'Operations: splitting and merging', 'real',
        '<tt>0.04</tt>', '0.04',
        """Same as <tt>h_rad_threshold</tt>, but only for cells in the core."""),

    'ga.BLG': ('Grid Adaptation (GA)', 'Boundary layer grid (BLG)', 'integer (0 or 1)',
        '<tt>0</tt>', '0',
        """Add a boundary layer at the main targets of a grid."""),

    'ga.BLG_n_layers': ('Grid Adaptation (GA)', 'Boundary layer grid (BLG)', 'integer',
        '<tt>0</tt>', '0',
        """Number of layers of the added boundary layer."""),

    'ga.BLG_rescaling_factor': ('Grid Adaptation (GA)', 'Boundary layer grid (BLG)', 'real',
        '<tt>2</tt>', '2',
        """Size of the boundary layer with respect to the upstream cells."""),

    'ga.BLG_smoothing_factors': ('Grid Adaptation (GA)', 'Boundary layer grid (BLG)', 'real array',
        '<tt>[1.2, 1.5]</tt>', '[1.2, 1.5]',
        """The first number is the threshold ratio of subsequent vertex displacement at which a rescaling needs to be done; the second is the maximal ratio allowed (clip)."""),

    'ga.rem_stickout_trias': ('Grid Adaptation (GA)', 'Special operations', 'integer (0 or 1)',
        '<tt>0</tt>', '0',
        """Remove triangles that are connected to the grid via only one face."""),

    'ga.rem_trias_tube': ('Grid Adaptation (GA)', 'Special operations', 'integer (0 or 1)',
        '<tt>0</tt>', '0',
        """Remove flux tubes with only two triangles."""),

    'ga.rem_outershell': ('Grid Adaptation (GA)', 'Special operations', 'integer (0 or 1)',
        '<tt>0</tt>', '0',
        """Remove or merge outer flux tubes with a triangle at both ends."""),

    'ga.rem_tube_outershell_threshold': ('Grid Adaptation (GA)', 'Special operations', 'real',
        '<tt>2</tt>', '2',
        """Threshold to select a flux tube to be merged with its neighboring tube (h_rad of neighboring tube / h_rad of boundary tube)."""),

    'ga.outershell_handling': ('Grid Adaptation (GA)', 'Special operations', 'string',
        "<tt>'merge'</tt>", 'merge',
        """Can be <tt>'remove'</tt> or <tt>'merge'</tt>."""),

    'ga.rem_stickout_quad': ('Grid Adaptation (GA)', 'Special operations', 'integer (0 or 1)',
        '<tt>0</tt>', '0',
        """Remove quads which are connected to the grid with only one face."""),

    'ga.split_noalignedquads': ('Grid Adaptation (GA)', 'Special operations', 'integer (0 or 1)',
        '<tt>1</tt>', '1',
        """Split quads without aligned faces."""),

    'ga.no_pents': ('Grid Adaptation (GA)', 'Splitting options', 'integer (0 or 1)',
        '<tt>1</tt>', '1',
        """Do not allow pentagons in the final grid."""),

    'ga.QTtype': ('Grid Adaptation (GA)', 'Splitting options', 'string',
        "<tt>'regular'</tt>", 'regular',
        """How to handle radial splitting at inclined boundaries: <tt>'regular'</tt> just splits a triangle radially; <tt>'pol-rad'</tt> continues poloidal splitting after the radial split of an inclined boundary face."""),

    'ga.split_out': ('Grid Adaptation (GA)', 'Splitting options', 'integer (0 or 1)',
        '<tt>0</tt>', '0',
        """Option to not split pentagons."""),

    'ga.splittype': ('Grid Adaptation (GA)', 'Splitting options', 'integer array',
        "not set by defaults (scalar field <tt>splittype</tt> defaults to <tt>'rad'</tt>)", '[]',
        """Type of splitting: 1 = radial splitting (reduce radial width of cells); 2 = poloidal splitting (reduce poloidal length of cells)."""),

    'ga.n_split': ('Grid Adaptation (GA)', 'Splitting options', 'integer array',
        '<tt>[20]</tt>', '[20]',
        """Number of allowed splitting operations."""),

    'ga.typeT': ('Grid Adaptation (GA)', 'Splitting options', 'string',
        "<tt>'cutcell'</tt>", 'cutcell',
        """Method to split a triangle: <tt>'stacked'</tt> splits it into two triangles; <tt>'cutcell'</tt> into a quad and a triangle."""),

    'ga.rad_type': ('Grid Adaptation (GA)', 'Splitting options', 'integer array',
        'not set by defaults (scalar field <tt>rad_type</tt> defaults to <tt>1</tt>)', '[]',
        """Criterion to apply radial splitting (see <tt>SelectSplitCell</tt>):
1 <tt>h_rad_psi</tt>: split cells with large psi width;
2 <tt>h_rad</tt>: split cells with large radial width;
3 <tt>pol_flux</tt>: split cells with large poloidal flux estimation based on the <tt>pol_flux_est</tt> distance function;
4 <tt>farSOL</tt>: split highly inclined triangles in the far SOL;
5 <tt>farSOL_refinements</tt>: split cells with large psi width in the far SOL;
6 <tt>farSOLrefinement_targets</tt>: split cells with large psi width and low boundary face inclination in the far SOL;
7 <tt>no_aligned_faces</tt>: split cells without aligned faces;
8 <tt>shaved_off_tubes</tt>: split cells in a tube which is concavely shaved off."""),

    'ga.pol_type': ('Grid Adaptation (GA)', 'Splitting options', 'integer array',
        'not set by defaults (scalar field <tt>pol_type</tt> defaults to <tt>1</tt>)', '[]',
        """Criterion to apply poloidal splitting (see <tt>SelectSplitCell</tt>):
1 <tt>trias_cvS</tt>: split triangles with largest surface area;
2 <tt>h_pol</tt>: split cells with largest poloidal length;
3 <tt>trias_farSOL</tt>: split triangles with largest surface area in the far SOL;
4 <tt>farSOLrefinement_hpol</tt>: split cells with largest poloidal length in the far SOL;
5 <tt>farSOLrefinement_targets</tt>: split cells in the far SOL with large poloidal length and low inclination at the boundary face."""),

    'ga.dist_function_threshold_split': ('Grid Adaptation (GA)', 'Splitting options', 'real',
        '<tt>0.9</tt>', '0.9',
        """Threshold on the distance function value for selecting a cell to split. The value should be lower than the threshold."""),

    'ga.dist_function_threshold_split_wall': ('Grid Adaptation (GA)', 'Splitting options', 'real',
        '<tt>0.6</tt>', '0.6',
        """Same, for the distance function with respect to the wall."""),

    'ga.no_hex': ('Grid Adaptation (GA)', 'Merging options', 'integer (0 or 1)',
        '<tt>1</tt>', '1',
        """Do not allow hexagonal cells in the final grid."""),

    'ga.merge_crit': ('Grid Adaptation (GA)', 'Merging options', 'integer array',
        '<tt>[4]</tt>', '[4]',
        """Criterion to select a face over which two cells are merged (see <tt>SelectMergingFace</tt>):
1 <tt>tria_to_quad</tt>: merge two triangles into quadrilaterals;
2 <tt>min_area</tt>: merge cells smaller than the mean surface area;
3 <tt>h_pol</tt>: merge cells with too small poloidal length;
4 <tt>bias</tt>: merge based on high bias between cells in poloidal direction;
5 <tt>pol_flux</tt>: merge cells with low poloidal flux estimation via the similarly named distance function;
6 <tt>h_rad</tt>: merge cells with psi width smaller than <tt>h_rad_threshold</tt>;
7 <tt>h_rad_core</tt>: merge cells in the core with radial width smaller than <tt>h_rad_core_threshold</tt>;
8 <tt>bias_rad_farSOL</tt>: merge cells with large radial bias in the far SOL;
9 <tt>bias_rad</tt>: merge cells with large radial bias;
10 <tt>skew_tria</tt>: merge triangles with low inclination and high aspect ratio."""),

    'ga.merge_h_pol_factor': ('Grid Adaptation (GA)', 'Merging options', 'real',
        '<tt>1</tt>', '1',
        """Factor to loosen the merge criterion based on poloidal length."""),

    'ga.n_merge': ('Grid Adaptation (GA)', 'Merging options', 'integer array',
        '<tt>[20]</tt>', '[20]',
        """Number of merging operations allowed."""),

    'ga.merge_bias_limit': ('Grid Adaptation (GA)', 'Merging options', 'real',
        '<tt>5</tt>', '5',
        """Threshold on bias to merge the cells. A merge is done when the real bias is larger than the threshold."""),

    'ga.dist_function_threshold_merge': ('Grid Adaptation (GA)', 'Merging options', 'real',
        '<tt>0.6</tt>', '0.6',
        """Threshold on the distance function value for selecting a face to merge over. The value should be lower than the threshold."""),

    'ga.no_pents_area_merge': ('Grid Adaptation (GA)', 'Pentagon options', 'integer (0 or 1)',
        '<tt>0</tt>', '0',
        """Use an area constraint on where pentagons are allowed during merging."""),

    'ga.no_pents_area_split': ('Grid Adaptation (GA)', 'Pentagon options', 'integer (0 or 1)',
        '<tt>0</tt>', '0',
        """Use an area constraint on where pentagons are allowed during splitting."""),

    'ga.no_pents_area_type': ('Grid Adaptation (GA)', 'Pentagon options', 'string',
        "<tt>'dist_function'</tt>", 'dist_function',
        """Method to define the area where no pentagons are allowed: <tt>'coordinates'</tt> uses the min/max R/Z options below to define a box; <tt>'dist_function'</tt> uses a distance function (its value should be lower than the split or merge threshold)."""),

    'ga.no_pents_area_maxR': ('Grid Adaptation (GA)', 'Pentagon options', 'real',
        '<tt>2.5</tt>', '2.5',
        """Maximum R of the box where no pentagons are allowed."""),

    'ga.no_pents_area_minR': ('Grid Adaptation (GA)', 'Pentagon options', 'real',
        '<tt>1</tt>', '1',
        """Minimum R of the box where no pentagons are allowed."""),

    'ga.no_pents_area_maxZ': ('Grid Adaptation (GA)', 'Pentagon options', 'real',
        '<tt>-0.9</tt>', '-0.9',
        """Maximum Z of the box where no pentagons are allowed."""),

    'ga.no_pents_area_minZ': ('Grid Adaptation (GA)', 'Pentagon options', 'real',
        '<tt>-2</tt>', '-2',
        """Minimum Z of the box where no pentagons are allowed."""),

    'ga.dist_function': ('Grid Adaptation (GA)', 'Distance function options', 'integer (0 or 1)',
        '<tt>1</tt>', '1',
        """Switch to construct distance functions."""),

    'ga.base_func': ('Grid Adaptation (GA)', 'Distance function options', 'string',
        "<tt>'exp(-dist/d)'</tt>", 'exp(-dist/d)',
        """Basic function for the construction of the distance function. Can only be <tt>'exp(-dist/d)'</tt>."""),

    'ga.d_rescale': ('Grid Adaptation (GA)', 'Distance function options', 'real',
        '<tt>0.5</tt>', '0.5',
        """Rescaling factor for the characteristic length of the distance function."""),

    'ga.d_rescale_wall': ('Grid Adaptation (GA)', 'Distance function options', 'real',
        '<tt>0.5</tt>', '0.5',
        """Same as <tt>d_rescale</tt>, but for the wall distance function."""),

    'ga.dist_type': ('Grid Adaptation (GA)', 'Distance function options', 'string',
        "<tt>'target_single_null'</tt>", 'target_single_null',
        """Type of distance function: <tt>'target_single_null'</tt> uses targets as reference; <tt>'target_to_vessel'</tt> uses the outer boundary of the mesh as reference; <tt>'pol_flux_est'</tt> uses the separatrix as reference."""),

    'ga.dist_type_wall': ('Grid Adaptation (GA)', 'Distance function options', 'string',
        "<tt>'target_to_vessel'</tt>", 'target_to_vessel',
        """Type of distance function used for the wall distance function (same options as <tt>ga.dist_type</tt>)."""),

    'ga.d_char_type': ('Grid Adaptation (GA)', 'Distance function options', 'string',
        "<tt>'min_Xpoint_dist'</tt>", 'min_Xpoint_dist',
        """Characteristic length used to construct the distance function: <tt>'min_Xpoint_dist'</tt> (minimal distance between targets and X-point) or <tt>'max_Xpoint_dist'</tt> (maximal distance)."""),

    'ga.plt_dist_func': ('Grid Adaptation (GA)', 'Distance function options', 'integer (0 or 1)',
        '<tt>0</tt>', '0',
        """Plot the distance functions."""),

    'ga.vxvol_style': ('Grid Adaptation (GA)', 'A posteriori adaptations', 'integer',
        '<tt>2</tt>', '2',
        """Style to interpolate from cell centers to vertices."""),

    'ga.apost_interpolation_meth': ('Grid Adaptation (GA)', 'A posteriori adaptations', 'string',
        "<tt>'barycentric'</tt>", 'barycentric',
        """Interpolation method; can be <tt>'barycentric'</tt> or <tt>'finite_element'</tt>."""),

    'ga.apost_interpolationC': ('Grid Adaptation (GA)', 'A posteriori adaptations', 'integer',
        '<tt>0</tt>', '0',
        """Level of continuity of the interpolant."""),

    'ga.apost_interpolationM': ('Grid Adaptation (GA)', 'A posteriori adaptations', 'integer',
        '<tt>1</tt>', '1',
        """Order of the interpolant."""),

    'ga.apost_meth': ('Grid Adaptation (GA)', 'A posteriori adaptations', 'string',
        "<tt>'grad'</tt>", 'grad',
        """Method to choose a cell to refine: <tt>'grad'</tt> (from read state and residual information to a newly adapted grid) or <tt>'res'</tt> (based on residual information)."""),

    'ga.apost_use_na': ('Grid Adaptation (GA)', 'A posteriori adaptations', 'integer (0 or 1)',
        '<tt>0</tt>', '0',
        """Use state field <tt>na</tt> to decide which cells to split."""),

    'ga.apost_use_ua': ('Grid Adaptation (GA)', 'A posteriori adaptations', 'integer (0 or 1)',
        '<tt>0</tt>', '0',
        """Use state field <tt>ua</tt> to decide which cells to split."""),

    'ga.apost_use_te': ('Grid Adaptation (GA)', 'A posteriori adaptations', 'integer (0 or 1)',
        '<tt>0</tt>', '0',
        """Use state field <tt>te</tt> to decide which cells to split."""),

    'ga.apost_use_ti': ('Grid Adaptation (GA)', 'A posteriori adaptations', 'integer (0 or 1)',
        '<tt>0</tt>', '0',
        """Use state field <tt>ti</tt> to decide which cells to split."""),

    'ga.apost_use_tn': ('Grid Adaptation (GA)', 'A posteriori adaptations', 'integer (0 or 1)',
        '<tt>0</tt>', '0',
        """Use state field <tt>tn</tt> to decide which cells to split."""),

    'ga.apost_use_po': ('Grid Adaptation (GA)', 'A posteriori adaptations', 'integer (0 or 1)',
        '<tt>0</tt>', '0',
        """Use state field <tt>po</tt> to decide which cells to split."""),

    'ga.apost_use_kt': ('Grid Adaptation (GA)', 'A posteriori adaptations', 'integer (0 or 1)',
        '<tt>0</tt>', '0',
        """Use state field <tt>kt</tt> to decide which cells to split."""),

    'ga.apost_use_zt': ('Grid Adaptation (GA)', 'A posteriori adaptations', 'integer (0 or 1)',
        '<tt>0</tt>', '0',
        """Use state field <tt>zt</tt> to decide which cells to split."""),

    'ga.apost_use_resco': ('Grid Adaptation (GA)', 'A posteriori adaptations', 'integer (0 or 1)',
        '<tt>0</tt>', '0',
        """Use residual <tt>resco</tt> to decide which cells to split."""),

    'ga.apost_use_resmo': ('Grid Adaptation (GA)', 'A posteriori adaptations', 'integer (0 or 1)',
        '<tt>0</tt>', '0',
        """Use residual <tt>resmo</tt> to decide which cells to split."""),

    'ga.apost_use_resmt': ('Grid Adaptation (GA)', 'A posteriori adaptations', 'integer (0 or 1)',
        '<tt>0</tt>', '0',
        """Use residual <tt>resmt</tt> to decide which cells to split."""),

    'ga.apost_use_reshe': ('Grid Adaptation (GA)', 'A posteriori adaptations', 'integer (0 or 1)',
        '<tt>0</tt>', '0',
        """Use residual <tt>reshe</tt> to decide which cells to split."""),

    'ga.apost_use_reshi': ('Grid Adaptation (GA)', 'A posteriori adaptations', 'integer (0 or 1)',
        '<tt>0</tt>', '0',
        """Use residual <tt>reshi</tt> to decide which cells to split."""),

    'ga.apost_use_reshn': ('Grid Adaptation (GA)', 'A posteriori adaptations', 'integer (0 or 1)',
        '<tt>0</tt>', '0',
        """Use residual <tt>reshn</tt> to decide which cells to split."""),

    'ga.apost_use_respo': ('Grid Adaptation (GA)', 'A posteriori adaptations', 'integer (0 or 1)',
        '<tt>0</tt>', '0',
        """Use residual <tt>respo</tt> to decide which cells to split."""),

    'ga.apost_use_reszt': ('Grid Adaptation (GA)', 'A posteriori adaptations', 'integer (0 or 1)',
        '<tt>0</tt>', '0',
        """Use residual <tt>reszt</tt> to decide which cells to split."""),

    'ga.apost_use_reskt': ('Grid Adaptation (GA)', 'A posteriori adaptations', 'integer (0 or 1)',
        '<tt>0</tt>', '0',
        """Use residual <tt>reskt</tt> to decide which cells to split."""),

}

# Switches of SOoptions.dat read by shapeopt
so_tooltips = {

    'so.main.goatfilepath': ('SO – General', '', 'string',
        '<tt>GOAToptions.dat</tt>', 'GOAToptions.dat',
        """Input filepath to read goat options.
<i>Not in switches.tex; read by ReadShapeOptimizationOptions (somod_userinput.F90) into goatfilepath.</i>"""),

    'so.main.writefilepath': ('SO – General', '', 'string',
        '<tt>so</tt>', 'so',
        """File path to which output should be written (without any extension - added separately)
<i>Not in switches.tex; read by ReadShapeOptimizationOptions (somod_userinput.F90) into writefilepath.</i>"""),

    'so.remesh.doremesh': ('SO – General', '', 'integer (0 or 1)',
        '<tt>1</tt>', '1',
        """Switch to turn remeshing off or on. If off, then the program will simply exit on a remeshing request. Hence, by default, this is turned on.
<i>Not in switches.tex; read by ReadShapeOptimizationOptions (somod_userinput.F90) into doremesh.</i>"""),

    'so.remesh.itmax': ('SO – General', '', 'integer',
        '<tt>10</tt>', '10',
        """Maximal number of remeshing steps that are allowed.
<i>Not in switches.tex; read by ReadShapeOptimizationOptions (somod_userinput.F90) into itmaxremesh.</i>"""),

    'so.dv.type': ('SO – General', '', 'string',
        '<tt>vesselcoordinates</tt>', 'vesselcoordinates',
        """Design variable type.
<i>Not in switches.tex; read by ReadDesignVariableOptionsSO (somod_userinput.F90) into type.</i>"""),

    'so.cfv.par.PLF.lambda': ('SO – Cost function', 'Polygon levelset function (PLF)', 'real',
        '<tt>1</tt>', '1',
        """Scaling constant for cost function.
<i>Not in switches.tex; read by ReadCostFunctionOptionsPLF (somod_userinput.F90) into lambda.</i>"""),

    'so.cfv.par.PLF.vesselinputfilepath': ('SO – Cost function', 'Polygon levelset function (PLF)', 'string',
        '<tt>GOAToptions.dat</tt>', 'GOAToptions.dat',
        """Path to the inputfile for vessel options. This is likely the same as the options file that defines the original vessel options.
<i>Not in switches.tex; read by ReadCostFunctionOptionsPLF (somod_userinput.F90) into vesselinputfilepath.</i>"""),

    'so.cfv.par.PLF.newvesselfilepath': ('SO – Cost function', 'Polygon levelset function (PLF)', 'string',
        '<tt>structure_new.dat</tt>', 'structure_new.dat',
        """Filepath to the new vessel structure (i.e. the new structure.dat file)
<i>Not in switches.tex; read by ReadCostFunctionOptionsPLF (somod_userinput.F90) into newvesselfilepath.</i>"""),

    'so.cfv.par.FA.lambda': ('SO – Cost function', 'Face angle (FA)', 'real',
        '<tt>1</tt>', '1',
        """Scaling constant for cost function.
<i>Not in switches.tex; read by ReadCostFunctionOptionsSOFA (somod_userinput.F90) into lambda.</i>"""),

    'so.cfv.par.FA.structureIDs': ('SO – Cost function', 'Face angle (FA)', 'integer array',
        'empty', '[]',
        """IDs of the structure where to impose the costfunction.
<i>Not in switches.tex; read by ReadCostFunctionOptionsSOFA (somod_userinput.F90) into structureids.</i>"""),

    'so.cfv.par.FA.vertIDs': ('SO – Cost function', 'Face angle (FA)', 'integer array',
        'empty', '[]',
        """IDs of the vertices where to impose the cost function (note: at least three subsequent IDs have to be present to have a cost function contribution).
<i>Not in switches.tex; read by ReadCostFunctionOptionsSOFA (somod_userinput.F90) into vertids.</i>"""),

    'so.cfv.type': ('SO – Cost function', '', 'string',
        '<tt>PLF</tt>', 'PLF',
        """Cost function type: 'PLF' (polygon levelset function), 'SOFA' (face angle), 'general' or 'no'.
<i>Not in switches.tex; read by ReadCostfunctionOptionsSO (somod_userinput.F90) into type.</i>"""),

    'so.cfv.dogoatreduction': ('SO – Cost function', '', 'integer (0 or 1)',
        '<tt>0</tt>', '0',
        """Make a reduced cost function by solving the GOAT equations for each cost function evaluation.
<i>Not in switches.tex; read by ReadCostfunctionOptionsSO (somod_userinput.F90) into dogoatreduction.</i>"""),

    'so.cfv.includesolps': ('SO – Cost function', '', 'integer (0 or 1)',
        '<tt>0</tt>', '0',
        """Include a SOLPS contribution. Requires also the GOAT reduction (dogoatreduction) to be active.
<i>Not in switches.tex; read by ReadCostfunctionOptionsSO (somod_userinput.F90) into includesolps.</i>"""),

    'so.cfv.par.hess.storagetype': ('SO – Cost function', 'Hessian approximation', 'string',
        '<tt>sparse</tt>', 'sparse',
        """Type of hessian approximation storage ('dense', 'sparse', or others)
<i>Not in switches.tex; read by ReadHessianApproximationOptionsSO (somod_userinput.F90) into storagetype.</i>"""),

    'so.cfv.par.hess.inithess': ('SO – Cost function', 'Hessian approximation', 'string',
        '<tt>diagonal</tt>', 'diagonal',
        """Initial hessian type ('diagonal')
<i>Not in switches.tex; read by ReadHessianApproximationOptionsSO (somod_userinput.F90) into inithess.</i>"""),

    'so.cfv.par.hess.updatemethod': ('SO – Cost function', 'Hessian approximation', 'string',
        '<tt>no</tt>', 'no',
        """Method to update the hessian (may depend on storage type, typically 'BFGS')
<i>Not in switches.tex; read by ReadHessianApproximationOptionsSO (somod_userinput.F90) into updatemethod.</i>"""),

    'so.cfv.par.hess.diagind': ('SO – Cost function', 'Hessian approximation', 'integer array',
        '<tt>[0]</tt>', '[0]',
        """Diagonal indices (relative to main diagonal) with non-zeros.
<i>Not in switches.tex; read by ReadHessianApproximationOptionsSO (somod_userinput.F90) into diagind.</i>"""),

    'so.cfv.par.hess.diagval': ('SO – Cost function', 'Hessian approximation', 'real array',
        '<tt>[1.0]</tt>', '[1.0]',
        """Values on the diagonal (for uniform values on separate diagonals, equal amount of values as diagonal indices, for non-uniform: specify equal to total number of elements)
<i>Not in switches.tex; read by ReadHessianApproximationOptionsSO (somod_userinput.F90) into diagval.</i>"""),

    'so.ec.par.fvp.structureIDs': ('SO – Constraints', 'Fixed vessel points', 'integer array',
        'empty', '[]',
        """Structure IDs of structures of which the vertices should be constrained.
<i>Not in switches.tex; read by ReadFixedVesselPointsConOptions (somod_userinput.F90) into structureids.</i>"""),

    'so.ec.par.fvp.vertIDs': ('SO – Constraints', 'Fixed vessel points', 'integer array',
        'empty', '[]',
        """IDs of specific vessel vertices (according to the original numbering in the structure.dat file) to be constrained.
<i>Not in switches.tex; read by ReadFixedVesselPointsConOptions (somod_userinput.F90) into vertids.</i>"""),

    'so.ec.par.fvf.structureIDs': ('SO – Constraints', 'Fixed vessel flux', 'integer array',
        'empty', '[]',
        """Structure IDs of structures of which the vertices should be constrained.
<i>Not in switches.tex; read by ReadFixedVesselFluxConOptions (somod_userinput.F90) into structureids.</i>"""),

    'so.ec.par.fvf.vertIDs': ('SO – Constraints', 'Fixed vessel flux', 'integer array',
        'empty', '[]',
        """IDs of specific vessel vertices (according to the original numbering in the structure.dat file) to be constrained.
<i>Not in switches.tex; read by ReadFixedVesselFluxConOptions (somod_userinput.F90) into vertids.</i>"""),

    'so.ec.par.vd.structureIDs': ('SO – Constraints', 'Vessel distance', 'integer array',
        'empty', '[]',
        """Structure IDs of structures of which the vertices should be constrained.
<i>Not in switches.tex; read by ReadVesselDistanceConOptions (somod_userinput.F90) into structureids.</i>"""),

    'so.ec.par.vd.vertIDs': ('SO – Constraints', 'Vessel distance', 'integer array',
        'empty', '[]',
        """IDs of specific vessel vertices (according to the original numbering in the structure.dat file) to be constrained.
<i>Not in switches.tex; read by ReadVesselDistanceConOptions (somod_userinput.F90) into vertids.</i>"""),

    'so.ec.par.vd.plftype': ('SO – Constraints', 'Vessel distance', 'string',
        '<tt>closedpolygon_exact</tt>', 'closedpolygon_exact',
        """Type of polygon levelset function.
<i>Not in switches.tex; read by ReadVesselDistanceConOptions (somod_userinput.F90) into plftype.</i>"""),

    'so.ec.par.vd.meth': ('SO – Constraints', 'Vessel distance', 'string',
        '<tt>uniform</tt>', 'uniform',
        """Options for closed polygon approximation.
<i>Not in switches.tex; read by ReadVesselDistanceConOptions (somod_userinput.F90) into meth.</i>"""),

    'so.ec.par.vdlb.d': ('SO – Constraints', 'Vessel distance', 'real',
        'not set by defaults', '',
        """Desired distance from the polygon of the vessel distance constraints. Note: the source reads this key, not so.ec.par.vd.d (somod_userinput.F90).
<i>Not in switches.tex; read by ReadVesselDistanceConOptions (somod_userinput.F90) into d.</i>"""),

    'so.ec.par.vd.resx': ('SO – Constraints', 'Vessel distance', 'integer',
        '<tt>100</tt>', '100',
        """Options for closed polygon approximation.
<i>Not in switches.tex; read by ReadVesselDistanceConOptions (somod_userinput.F90) into resx.</i>"""),

    'so.ec.par.vd.resy': ('SO – Constraints', 'Vessel distance', 'integer',
        '<tt>100</tt>', '100',
        """Options for closed polygon approximation.
<i>Not in switches.tex; read by ReadVesselDistanceConOptions (somod_userinput.F90) into resy.</i>"""),

    'so.ec.par.vd.offsetx': ('SO – Constraints', 'Vessel distance', 'real',
        '<tt>0.05</tt>', '0.05',
        """Options for closed polygon approximation.
<i>Not in switches.tex; read by ReadVesselDistanceConOptions (somod_userinput.F90) into offsetx.</i>"""),

    'so.ec.par.vd.offsety': ('SO – Constraints', 'Vessel distance', 'real',
        '<tt>0.05</tt>', '0.05',
        """Options for closed polygon approximation.
<i>Not in switches.tex; read by ReadVesselDistanceConOptions (somod_userinput.F90) into offsety.</i>"""),

    'so.ec.par.vd.M': ('SO – Constraints', 'Vessel distance', 'integer',
        '<tt>6</tt>', '6',
        """Options for closed polygon approximation.
<i>Not in switches.tex; read by ReadVesselDistanceConOptions (somod_userinput.F90) into m.</i>"""),

    'so.ec.par.vd.C': ('SO – Constraints', 'Vessel distance', 'integer',
        '<tt>3</tt>', '3',
        """Options for closed polygon approximation.
<i>Not in switches.tex; read by ReadVesselDistanceConOptions (somod_userinput.F90) into c.</i>"""),

    'so.ec.par.vd.xp': ('SO – Constraints', 'Vessel distance', 'real array',
        'empty', '[]',
        """Polygon coordinates.
<i>Not in switches.tex; read by ReadVesselDistanceConOptions (somod_userinput.F90) into xp.</i>"""),

    'so.ec.par.vd.yp': ('SO – Constraints', 'Vessel distance', 'real array',
        'empty', '[]',
        """Polygon coordinates.
<i>Not in switches.tex; read by ReadVesselDistanceConOptions (somod_userinput.F90) into yp.</i>"""),

    'so.inec.par.vdub.structureIDs': ('SO – Constraints', 'Vessel distance upper bound', 'integer array',
        'empty', '[]',
        """Structure IDs of structures of which the vertices should be constrained.
<i>Not in switches.tex; read by ReadVesselUpperBoundConOptions (somod_userinput.F90) into structureids.</i>"""),

    'so.inec.par.vdub.vertIDs': ('SO – Constraints', 'Vessel distance upper bound', 'integer array',
        'empty', '[]',
        """IDs of specific vessel vertices (according to the original numbering in the structure.dat file) to be constrained.
<i>Not in switches.tex; read by ReadVesselUpperBoundConOptions (somod_userinput.F90) into vertids.</i>"""),

    'so.inec.par.vdub.plftype': ('SO – Constraints', 'Vessel distance upper bound', 'string',
        '<tt>closedpolygon_exact</tt>', 'closedpolygon_exact',
        """Type of polygon levelset function.
<i>Not in switches.tex; read by ReadVesselUpperBoundConOptions (somod_userinput.F90) into plftype.</i>"""),

    'so.inec.par.vdub.meth': ('SO – Constraints', 'Vessel distance upper bound', 'string',
        '<tt>uniform</tt>', 'uniform',
        """Options for closed polygon approximation.
<i>Not in switches.tex; read by ReadVesselUpperBoundConOptions (somod_userinput.F90) into meth.</i>"""),

    'so.inec.par.vdlb.d': ('SO – Constraints', 'Vessel distance lower bound', 'real',
        'not set by defaults', '',
        """Desired distance from the polygon of the vessel distance lower bound and also of the upper bound constraints. Note: the source reads this key for both bounds, the upper bound does not read so.inec.par.vdub.d (somod_userinput.F90).
<i>Not in switches.tex; read by ReadVesselUpperBoundConOptions (somod_userinput.F90) into d.</i>"""),

    'so.inec.par.vdub.resx': ('SO – Constraints', 'Vessel distance upper bound', 'integer',
        '<tt>100</tt>', '100',
        """Options for closed polygon approximation.
<i>Not in switches.tex; read by ReadVesselUpperBoundConOptions (somod_userinput.F90) into resx.</i>"""),

    'so.inec.par.vdub.resy': ('SO – Constraints', 'Vessel distance upper bound', 'integer',
        '<tt>100</tt>', '100',
        """Options for closed polygon approximation.
<i>Not in switches.tex; read by ReadVesselUpperBoundConOptions (somod_userinput.F90) into resy.</i>"""),

    'so.inec.par.vdub.offsetx': ('SO – Constraints', 'Vessel distance upper bound', 'real',
        '<tt>0.05</tt>', '0.05',
        """Options for closed polygon approximation.
<i>Not in switches.tex; read by ReadVesselUpperBoundConOptions (somod_userinput.F90) into offsetx.</i>"""),

    'so.inec.par.vdub.offsety': ('SO – Constraints', 'Vessel distance upper bound', 'real',
        '<tt>0.05</tt>', '0.05',
        """Options for closed polygon approximation.
<i>Not in switches.tex; read by ReadVesselUpperBoundConOptions (somod_userinput.F90) into offsety.</i>"""),

    'so.inec.par.vdub.M': ('SO – Constraints', 'Vessel distance upper bound', 'integer',
        '<tt>6</tt>', '6',
        """Options for closed polygon approximation.
<i>Not in switches.tex; read by ReadVesselUpperBoundConOptions (somod_userinput.F90) into m.</i>"""),

    'so.inec.par.vdub.C': ('SO – Constraints', 'Vessel distance upper bound', 'integer',
        '<tt>3</tt>', '3',
        """Options for closed polygon approximation.
<i>Not in switches.tex; read by ReadVesselUpperBoundConOptions (somod_userinput.F90) into c.</i>"""),

    'so.inec.par.vdub.xp': ('SO – Constraints', 'Vessel distance upper bound', 'real array',
        'empty', '[]',
        """Polygon coordinates.
<i>Not in switches.tex; read by ReadVesselUpperBoundConOptions (somod_userinput.F90) into xp.</i>"""),

    'so.inec.par.vdub.yp': ('SO – Constraints', 'Vessel distance upper bound', 'real array',
        'empty', '[]',
        """Polygon coordinates.
<i>Not in switches.tex; read by ReadVesselUpperBoundConOptions (somod_userinput.F90) into yp.</i>"""),

    'so.inec.par.vdlb.structureIDs': ('SO – Constraints', 'Vessel distance lower bound', 'integer array',
        'empty', '[]',
        """Structure IDs of structures of which the vertices should be constrained.
<i>Not in switches.tex; read by ReadVesselLowerBoundConOptions (somod_userinput.F90) into structureids.</i>"""),

    'so.inec.par.vdlb.vertIDs': ('SO – Constraints', 'Vessel distance lower bound', 'integer array',
        'empty', '[]',
        """IDs of specific vessel vertices (according to the original numbering in the structure.dat file) to be constrained.
<i>Not in switches.tex; read by ReadVesselLowerBoundConOptions (somod_userinput.F90) into vertids.</i>"""),

    'so.inec.par.vdlb.plftype': ('SO – Constraints', 'Vessel distance lower bound', 'string',
        '<tt>closedpolygon_exact</tt>', 'closedpolygon_exact',
        """Type of polygon levelset function.
<i>Not in switches.tex; read by ReadVesselLowerBoundConOptions (somod_userinput.F90) into plftype.</i>"""),

    'so.inec.par.vdlb.meth': ('SO – Constraints', 'Vessel distance lower bound', 'string',
        '<tt>uniform</tt>', 'uniform',
        """Options for closed polygon approximation.
<i>Not in switches.tex; read by ReadVesselLowerBoundConOptions (somod_userinput.F90) into meth.</i>"""),

    'so.inec.par.vdlb.resx': ('SO – Constraints', 'Vessel distance lower bound', 'integer',
        '<tt>100</tt>', '100',
        """Options for closed polygon approximation.
<i>Not in switches.tex; read by ReadVesselLowerBoundConOptions (somod_userinput.F90) into resx.</i>"""),

    'so.inec.par.vdlb.resy': ('SO – Constraints', 'Vessel distance lower bound', 'integer',
        '<tt>100</tt>', '100',
        """Options for closed polygon approximation.
<i>Not in switches.tex; read by ReadVesselLowerBoundConOptions (somod_userinput.F90) into resy.</i>"""),

    'so.inec.par.vdlb.offsetx': ('SO – Constraints', 'Vessel distance lower bound', 'real',
        '<tt>0.05</tt>', '0.05',
        """Options for closed polygon approximation.
<i>Not in switches.tex; read by ReadVesselLowerBoundConOptions (somod_userinput.F90) into offsetx.</i>"""),

    'so.inec.par.vdlb.offsety': ('SO – Constraints', 'Vessel distance lower bound', 'real',
        '<tt>0.05</tt>', '0.05',
        """Options for closed polygon approximation.
<i>Not in switches.tex; read by ReadVesselLowerBoundConOptions (somod_userinput.F90) into offsety.</i>"""),

    'so.inec.par.vdlb.M': ('SO – Constraints', 'Vessel distance lower bound', 'integer',
        '<tt>6</tt>', '6',
        """Options for closed polygon approximation.
<i>Not in switches.tex; read by ReadVesselLowerBoundConOptions (somod_userinput.F90) into m.</i>"""),

    'so.inec.par.vdlb.C': ('SO – Constraints', 'Vessel distance lower bound', 'integer',
        '<tt>3</tt>', '3',
        """Options for closed polygon approximation.
<i>Not in switches.tex; read by ReadVesselLowerBoundConOptions (somod_userinput.F90) into c.</i>"""),

    'so.inec.par.vad.structureIDs': ('SO – Constraints', 'Vessel angle difference', 'integer array',
        'empty', '[]',
        """Structure IDs of structures of which the vertices should be constrained.
<i>Not in switches.tex; read by ReadVesselAngleDifferenceConOptions (somod_userinput.F90) into structureids.</i>"""),

    'so.inec.par.vad.vertIDs': ('SO – Constraints', 'Vessel angle difference', 'integer array',
        'empty', '[]',
        """IDs of specific vessel vertices (according to the original numbering in the structure.dat file) to be constrained.
<i>Not in switches.tex; read by ReadVesselAngleDifferenceConOptions (somod_userinput.F90) into vertids.</i>"""),

    'so.inec.par.vad.dthetas': ('SO – Constraints', 'Vessel angle difference', 'real array',
        'empty', '[]',
        """Bound for angle deviation (structure based). In degrees, converted to radians when read.
<i>Not in switches.tex; read by ReadVesselAngleDifferenceConOptions (somod_userinput.F90) into dthetas.</i>"""),

    'so.inec.par.vad.dthetav': ('SO – Constraints', 'Vessel angle difference', 'real array',
        'empty', '[]',
        """Same as dthetas, but vertID based (should have the same size). In degrees.
<i>Not in switches.tex; read by ReadVesselAngleDifferenceConOptions (somod_userinput.F90) into dthetav.</i>"""),

    'so.inec.par.vad.alpha': ('SO – Constraints', 'Vessel angle difference', 'real',
        '<tt>5</tt> degrees', '5',
        """Minimal angle (scalar, one value). In degrees, converted to radians when read. Set it in the file: without it, the default (already in radians) is converted again (somod_userinput.F90).
<i>Not in switches.tex; read by ReadVesselAngleDifferenceConOptions (somod_userinput.F90) into alpha.</i>"""),

    'so.ec.fixedvesselpoints': ('SO – Constraints', '', 'integer',
        '<tt>0</tt>', '0',
        """Impose the fixed vessel points constraints if 1.
<i>Not in switches.tex; read by ReadConstraintOptionsSO (somod_userinput.F90) into fixedvesselpoints.</i>"""),

    'so.ec.fixedvesselflux': ('SO – Constraints', '', 'integer',
        '<tt>0</tt>', '0',
        """Impose the fixed vessel flux constraints if 1.
<i>Not in switches.tex; read by ReadConstraintOptionsSO (somod_userinput.F90) into fixedvesselflux.</i>"""),

    'so.ec.goat': ('SO – Constraints', '', 'integer',
        '<tt>0</tt>', '0',
        """Impose the GOAT grid deformation constraints if 1. Their options are read separately (gd. switches of the GOAT options file).
<i>Not in switches.tex; read by ReadConstraintOptionsSO (somod_userinput.F90) into goat.</i>"""),

    'so.inec.vesselupperbound': ('SO – Constraints', '', 'integer',
        '<tt>0</tt>', '0',
        """Impose the vessel distance upper bound constraints if 1.
<i>Not in switches.tex; read by ReadConstraintOptionsSO (somod_userinput.F90) into vesselupperbound.</i>"""),

    'so.inec.vessellowerbound': ('SO – Constraints', '', 'integer',
        '<tt>0</tt>', '0',
        """Impose the vessel distance lower bound constraints if 1.
<i>Not in switches.tex; read by ReadConstraintOptionsSO (somod_userinput.F90) into vessellowerbound.</i>"""),

    'so.inec.vesselangledifference': ('SO – Constraints', '', 'integer',
        '<tt>0</tt>', '0',
        """Impose the vessel angle difference constraints if 1.
<i>Not in switches.tex; read by ReadConstraintOptionsSO (somod_userinput.F90) into vesselangledifference.</i>"""),

    'so.opt.num.itmax': ('SO – Optimization', 'Numerics', 'integer',
        '<tt>5</tt>', '5',
        """Maximum number of iterations.
<i>Not in switches.tex; read by ReadNumOptions (optmod_numerics.F90) into maxit.</i>"""),

    'so.opt.num.verbosity': ('SO – Optimization', 'Numerics', 'integer',
        '<tt>1</tt>', '1',
        """Verbosity level of printing.
<i>Not in switches.tex; read by ReadNumOptions (optmod_numerics.F90) into verbosity.</i>"""),

    'so.opt.num.tol': ('SO – Optimization', 'Numerics', 'real',
        '<tt>1e-6</tt>', '1e-6',
        """Tolerance to which the solver has to solve.
<i>Not in switches.tex; read by ReadNumOptions (optmod_numerics.F90) into tol.</i>"""),

    'so.opt.num.useproblemrelaxation': ('SO – Optimization', 'Numerics', 'integer (0 or 1)',
        '<tt>0</tt>', '0',
        """Use problem-specific KKT relaxation routine.
<i>Not in switches.tex; read by ReadNumKKTOptions (optmod_numerics.F90) into useproblemrelaxation.</i>"""),

    'so.opt.num.rxf': ('SO – Optimization', 'Numerics', 'real',
        '<tt>1e0</tt>', '1e0',
        """Relaxation factor on the cost function hessian (sum(abs(hessJ,2))*unity matrix*rxf is added). Higher rxf -&gt; more relaxation -&gt; (normally) better convergence. Set to zero for no relaxation.
<i>Not in switches.tex; read by ReadNumKKTOptions (optmod_numerics.F90) into rxf.</i>"""),

    'so.opt.num.rxfdec': ('SO – Optimization', 'Numerics', 'real',
        '<tt>0.98</tt>', '0.98',
        """Relaxation reduction factor per iteration, i.e. the next iteration, rxf_new = rxf_old*rxfdec. Set to one for constant relaxation factor. Set smaller to one to reduce relaxation factor (0.98 works good in most cases)
<i>Not in switches.tex; read by ReadNumKKTOptions (optmod_numerics.F90) into rxfdec.</i>"""),

    'so.opt.num.rxfmin': ('SO – Optimization', 'Numerics', 'real',
        '<tt>2e-2</tt>', '2e-2',
        """Minimal value of relaxation factor.
<i>Not in switches.tex; read by ReadNumKKTOptions (optmod_numerics.F90) into rxfmin.</i>"""),

    'so.opt.num.rxfdesign': ('SO – Optimization', 'Numerics', 'real',
        '<tt>1</tt>', '1',
        """Relaxation factor on the design update. Rescales the design update as x_new = x_old + rxfdesign*delta x. smaller values -&gt; slower convergence, yet more stable. Set to one for no relaxation.
<i>Not in switches.tex; read by ReadNumKKTOptions (optmod_numerics.F90) into rxfdesign.</i>"""),

    'so.opt.num.checkoutputfile': ('SO – Optimization', 'Numerics', 'string',
        '<tt>FDchecker</tt>', 'FDchecker',
        """Output file where to write results (is appended with .dat file and with _cfv, _eqcon, _ineqcon resp.)
<i>Not in switches.tex; read by ReadNumKKTOptions (optmod_numerics.F90) into checkoutputfile.</i>"""),

    'so.opt.num.checkcfvgradient': ('SO – Optimization', 'Numerics', 'integer (0 or 1)',
        '<tt>0</tt>', '0',
        """Do FD checks on gradient and hessian.
<i>Not in switches.tex; read by ReadNumKKTOptions (optmod_numerics.F90) into checkcfvgradient.</i>"""),

    'so.opt.num.checkeqcongradient': ('SO – Optimization', 'Numerics', 'integer (0 or 1)',
        '<tt>0</tt>', '0',
        """Do FD checks on gradient and hessian.
<i>Not in switches.tex; read by ReadNumKKTOptions (optmod_numerics.F90) into checkeqcongradient.</i>"""),

    'so.opt.num.checkineqcongradient': ('SO – Optimization', 'Numerics', 'integer (0 or 1)',
        '<tt>0</tt>', '0',
        """Do FD checks on gradient and hessian.
<i>Not in switches.tex; read by ReadNumKKTOptions (optmod_numerics.F90) into checkineqcongradient.</i>"""),

    'so.opt.num.checklaggradient': ('SO – Optimization', 'Numerics', 'integer (0 or 1)',
        '<tt>0</tt>', '0',
        """Do FD checks on gradient and hessian.
<i>Not in switches.tex; read by ReadNumKKTOptions (optmod_numerics.F90) into checklaggradient.</i>"""),

    'so.opt.num.checkcfvhessian': ('SO – Optimization', 'Numerics', 'integer (0 or 1)',
        '<tt>0</tt>', '0',
        """Do FD checks on gradient and hessian.
<i>Not in switches.tex; read by ReadNumKKTOptions (optmod_numerics.F90) into checkcfvhessian.</i>"""),

    'so.opt.num.checkeqconhessian': ('SO – Optimization', 'Numerics', 'integer (0 or 1)',
        '<tt>0</tt>', '0',
        """Do FD checks on gradient and hessian.
<i>Not in switches.tex; read by ReadNumKKTOptions (optmod_numerics.F90) into checkeqconhessian.</i>"""),

    'so.opt.num.checkineqconhessian': ('SO – Optimization', 'Numerics', 'integer (0 or 1)',
        '<tt>0</tt>', '0',
        """Do FD checks on gradient and hessian.
<i>Not in switches.tex; read by ReadNumKKTOptions (optmod_numerics.F90) into checkineqconhessian.</i>"""),

    'so.opt.num.checklaghessian': ('SO – Optimization', 'Numerics', 'integer (0 or 1)',
        '<tt>0</tt>', '0',
        """Do FD checks on gradient and hessian.
<i>Not in switches.tex; read by ReadNumKKTOptions (optmod_numerics.F90) into checklaghessian.</i>"""),

    'so.opt.num.checkcfvvars': ('SO – Optimization', 'Numerics', 'integer array',
        'empty', '[]',
        """Variable IDs to check with FD.
<i>Not in switches.tex; read by ReadNumKKTOptions (optmod_numerics.F90) into checkcfvvars.</i>"""),

    'so.opt.num.checkeqconvars': ('SO – Optimization', 'Numerics', 'integer array',
        'empty', '[]',
        """Variable IDs to check with FD.
<i>Not in switches.tex; read by ReadNumKKTOptions (optmod_numerics.F90) into checkeqconvars.</i>"""),

    'so.opt.num.checkineqconvars': ('SO – Optimization', 'Numerics', 'integer array',
        'empty', '[]',
        """Variable IDs to check with FD.
<i>Not in switches.tex; read by ReadNumKKTOptions (optmod_numerics.F90) into checkineqconvars.</i>"""),

    'so.opt.num.checkeqconeqs': ('SO – Optimization', 'Numerics', 'integer array',
        'empty', '[]',
        """Equation IDs to check with FD (only for eqcon, ineqcon)
<i>Not in switches.tex; read by ReadNumKKTOptions (optmod_numerics.F90) into checkeqconeqs.</i>"""),

    'so.opt.num.checkineqconeqs': ('SO – Optimization', 'Numerics', 'integer array',
        'empty', '[]',
        """Equation IDs to check with FD (only for eqcon, ineqcon)
<i>Not in switches.tex; read by ReadNumKKTOptions (optmod_numerics.F90) into checkineqconeqs.</i>"""),

    'so.opt.num.checklagvars': ('SO – Optimization', 'Numerics', 'integer array',
        'empty', '[]',
        """Variable IDs to check with FD.
<i>Not in switches.tex; read by ReadNumKKTOptions (optmod_numerics.F90) into checklagvars.</i>"""),

    'so.opt.num.FDsteps': ('SO – Optimization', 'Numerics', 'real array',
        'empty', '[]',
        """Step sizes (absolute) for FD.
<i>Not in switches.tex; read by ReadNumKKTOptions (optmod_numerics.F90) into fdsteps.</i>"""),

    'so.opt.num.ls.type': ('SO – Optimization', 'Line search', 'string',
        '<tt>backtracking_soc</tt>', 'backtracking_soc',
        """Type of linesearch, e.g. 'wolfe' or 'backtracking'.
<i>Not in switches.tex; read by ReadNumLSOptions (optmod_numerics.F90) into type.</i>"""),

    'so.opt.num.ls.meritfunction': ('SO – Optimization', 'Line search', 'string',
        '<tt>l1</tt>', 'l1',
        """Type of merit function to use, e.g. 'l1'.
<i>Not in switches.tex; read by ReadNumLSOptions (optmod_numerics.F90) into meritfunction.</i>"""),

    'so.opt.num.ls.dolinesearch': ('SO – Optimization', 'Line search', 'integer (0 or 1)',
        '<tt>1</tt>', '1',
        """Logical to decide whether to do a linesearch.
<i>Not in switches.tex; read by ReadNumLSOptions (optmod_numerics.F90) into dolinesearch.</i>"""),

    'so.opt.num.ls.itmax': ('SO – Optimization', 'Line search', 'integer',
        '<tt>8</tt>', '8',
        """Maximal number of linesearch iterations.
<i>Not in switches.tex; read by ReadNumLSOptions (optmod_numerics.F90) into maxit.</i>"""),

    'so.opt.num.ls.verbosity': ('SO – Optimization', 'Line search', 'integer',
        '<tt>1</tt>', '1',
        """Verbosity level of printing.
<i>Not in switches.tex; read by ReadNumLSOptions (optmod_numerics.F90) into verbosity.</i>"""),

    'so.opt.num.ls.dec': ('SO – Optimization', 'Line search', 'real',
        '<tt>0.5</tt>', '0.5',
        """Decrease factor if cost function reduction is insufficient.
<i>Not in switches.tex; read by ReadNumLSOptions (optmod_numerics.F90) into dec.</i>"""),

    'so.opt.num.ls.inc': ('SO – Optimization', 'Line search', 'real',
        '<tt>2</tt>', '2',
        """Increase factor if gradient condition is insufficient.
<i>Not in switches.tex; read by ReadNumLSOptions (optmod_numerics.F90) into inc.</i>"""),

    'so.opt.num.ls.c1': ('SO – Optimization', 'Line search', 'real',
        '<tt>1e-4</tt>', '1e-4',
        """Constant for first condition.
<i>Not in switches.tex; read by ReadNumLSOptions (optmod_numerics.F90) into c1.</i>"""),

    'so.opt.num.ls.c2': ('SO – Optimization', 'Line search', 'real',
        '<tt>0.9</tt>', '0.9',
        """Constant for second condition.
<i>Not in switches.tex; read by ReadNumLSOptions (optmod_numerics.F90) into c2.</i>"""),

    'so.opt.num.ls.mf.delta': ('SO – Optimization', 'Line search', 'real',
        '<tt>1e-4</tt>', '1e-4',
        """Constant for merit function.
<i>Not in switches.tex; read by ReadNumLSOptions (optmod_numerics.F90) into mfdelta.</i>"""),

    'so.opt.num.ls.mf.penfactol': ('SO – Optimization', 'Line search', 'real',
        '<tt>1e-12</tt>', '1e-12',
        """Tolerance under which the default penalization factor becomes active for the merit function.
<i>Not in switches.tex; read by ReadNumLSOptions (optmod_numerics.F90) into mfpenfactol.</i>"""),

    'so.opt.num.ls.mf.penfacdef': ('SO – Optimization', 'Line search', 'real',
        '<tt>1</tt>', '1',
        """Default penalization factor, used in initial iterate.
<i>Not in switches.tex; read by ReadNumLSOptions (optmod_numerics.F90) into mfpenfacdef.</i>"""),

    'so.opt.num.ncp.ncpfun': ('SO – Optimization', 'NCP function', 'string',
        '<tt>max</tt>', 'max',
        """Nonlinear complementarity problem function: 'max', 'FB' (Fisher-Burmeister) or 'FBsmooth'.
<i>Not in switches.tex; read by ReadNumNCPOptions (optmod_numerics.F90) into ncpfun.</i>"""),

    'so.opt.num.ncp.alpha': ('SO – Optimization', 'NCP function', 'real',
        '<tt>1</tt>', '1',
        """Numerical parameter of the 'max' and 'FBsmooth' NCP functions.
<i>Not in switches.tex; read by ReadNumNCPOptions (optmod_numerics.F90) into alpha.</i>"""),

    'so.opt.ls.solvername': ('SO – Optimization', 'Linear solver', 'string',
        '<tt>umfpack</tt>', 'umfpack',
        """Name of the solver to be used (lowercase), e.g. 'mumps', 'umfpack', 'lapack'.
<i>Not in switches.tex; read by ReadDLinearSolverOptions (mod_linearsolverinterface.F90) into solvername.</i>"""),

    'so.opt.ls.verbosity': ('SO – Optimization', 'Linear solver', 'integer',
        '<tt>1</tt>', '1',
        """Level of output printing. Default is 1 (errors), higher than one prints out additional debugging and performance information, if available. Zero suppresses nearly all output and should not be used.
<i>Not in switches.tex; read by ReadDLinearSolverOptions (mod_linearsolverinterface.F90) into verbosity.</i>"""),

}
