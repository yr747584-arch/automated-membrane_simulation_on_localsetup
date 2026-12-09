import parmed as pmd

# Load AMBER topology + coordinates
parm = pmd.load_file('protein_mem.prmtop', '02_Min2.rst')

# Save in GROMACS format
parm.save('topol.top')
parm.save('system.gro')
