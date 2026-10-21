# CMFA
For project in Computational Methods for Astrophysics 


## To run cloud_wind_2D:

build the code:

```zsh
cd cloud_wind_2D
setup.pl -d=2 -v=2
make -j 4
```

### Cloud crushing case 

```zsh
mpirun -np 4 ./amrvac -i amrvac.par cloud_crushing.par
```

The output files named like `cc_chi10_M1p2_`.




### Bubble drag case

```zsh
mpirun -np 4 ./amrvac -i amrvac.par bubble_drag.par
```

The output files named like `bd_chi0p1_M0p8_`.



### Note:

`amrvac.par` contains all the settings. The second .par file int he mpirun command changes only some settings.
(for example the density contrast and the wind speed)
Both cases use the same `amrvac` program, so you do not have to build again.