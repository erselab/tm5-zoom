# Instructions on how to run the toolset with TM5-MP

## Initial set-up and resource file

Running with TM5-MP requires a working set-up for the *classic* TM5 system, provided by one main RC file. For this documentation, I will call it `${tm5.rc}`. One example that is found in this branch is the file `glb3x2-IS.rc`. To make this set-up work with TM5-MP, an additional file, e.g. `${tm5-MP.rc}`, is needed which includes `${tm5.rc}` as the base script, and then further defines a number of k/v pairs that are required by TM5-MP. An example is given by `glb3x2-IS-MP.rc`, which at the very top includes `glb3x2-IS.rc`.

Inside the `${tm5-MP.rc}` RC file, one main key-value pair sets off the logic that lets the following scripts know whether you want to run the TM5-MP code, or not: `my.tm5mp.use` must be set to `T` (true).

The TM5-MP executable has be to compiled separtely outside of the classic 4DVAR framework. As of now, it is not possible (or advisable) to call the TM5-MP compilation step from within the classic setup using its scripts. TM5-MP is compiled by going into that source directory and then calling, for example, `./bin/run-TM5-MP rc/sbasu/discover/TM5-MP-jobtree-discover.rc`. Since the classic set-up and the compilation step of TM5-MP are not coordinated, **you must ensure that the TM5-MP configuration is compatible with your classic TM5 configuration**.

After compilation, note down the location of the TM5-MP executable. Inside your `${tm5-MP.rc}`, you **must** point the key `my.tm5mp.exe` to this path. Further, `my.tmp.sourcedir` must point to the source directory in which the TM5-MP source code lies. These are manually set and there is no way to infer those values dynamically.

The run script that builds the correct RC files that are ingested into either version of TM5 is `./user/psomkuti/scripts/fwd-discover.py` here (and only tested on the NASA Discover infrastructure as of now). Note that at runtime, the following script will be copied into the main run directory: `./proj/tracer/CO2/py/RunTM5.py`. Inside this script, the RC file supplied to `fwd-discover` is (partially) resolved and a check is made for `my.tmp5mp.exe`: if the key exists, the `RunTM5MP_base` file is called to import the base class for `RunTM5`, which itself contains custom code to perform the correct set-up for TM5-MP (such as reversing the time ranges for an adjoint run).


## Step-by-step

With the classic TM5 RC file, you will start by making sure the classic code is compiled correctly via (for example):

`./user/psomkuti/scripts/fwd-discover.py --start 2018 1 1 --end 2019 1 1 --compile setup ${tm5.rc}`

Note the `--compile` flag; this step will setup the emissions etc., and also compile the classic TM5 as well as copy the needed Python scripts to run the model. This step is needed even if you do not wish to run the classic model. It is important here that the `--compile` flag is used **with the classic RC file**.

After the set up is complete, you should be able to initiate the run via

`./user/psomkuti/scripts/fwd-discover.py --start 2018 1 1 --end 2019 1 initiate ${tm5-MP.rc}`

or (on in an interactive session), for example

`./user/psomkuti/scripts/fwd-discover.py --start 2018 1 1 --end 2019 1 forward ${tm5-MP.rc}`

## Miscellaneous

### OK file

In TM5-MP, the so-called OK file `tm5.ok` is generate in the exec directory, not the output directory. It is possible to alter the source code in order have that file be produced in the output directory, however that would require dragging the rcFile object through a number of functions. I considered that not very elegant, hence an alternative solution was implemented. In `RunTM5MP_base.py`, there are functions `copy_okfile` and `delete_okfile`, which copy the OK file from the exec directory to the output directory after running TM5MP. Thus, all other scripts will find an OK file in the "usual" place.
