# CMFA
For project in Computational Methods for Astrophysics 


## To run:
build:
```zsh
cd ~\cloud_wind_cylndr2D
setup.pl -d=2 -v=2
make -j 4
```

### Run

```zsh
mpirun -np 4 ./amrvac -i amrvac.par 
```

### Output files 
Located in outputs folder
.vtu files for paraview or visit
history.csv holding more frame data
t_cc+reflect.pvsm - this file is a save state for paraview. If opened along with the .vtus it will automatically load the axis aligned reflection filter and add the t_cc label on the simulation.

