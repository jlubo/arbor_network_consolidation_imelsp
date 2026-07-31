# Arbor simulation of neuronal circuits with a detailed synaptic tagging model depending on synaptic actin dynamics and postsynaptic density

This package employs the [Arbor simulator library](https://arbor-sim.org) to simulate neuronal circuits with synaptic plasticity. The long-term plasticity model that is employed features a calcium-based early phase and a late phase that is described by a detailed synaptic tagging model. 
For details on the underlying model, please see [this](https://doi.org/10.1101/2025.02.18.638822) related paper - and please consider [citing it](BIBTEX.md) if you find this package useful.

Note that this package has been based on the implementation of a network model with a less detailed synaptic tagging formulation, which can be found [here](https://github.com/jlubo/arbor_network_consolidation).

### Provided code
The main simulation code is found in `arborNetworkConsolidation.py`. The code in `plotResults.py` is used to plot the results and is called automatically after a simulation is finished (but it can also be used on its own). The file `outputUtilities.py` provides additional utility functions that are needed. The parameter configurations for different types of simulations are provided by means of `*.json` files. The neuron and synapse mechanisms are provided in the [Arbor NMODL format](https://docs.arbor-sim.org/en/v0.10.0/fileformat/nmodl.html) in the files `mechanisms/*.mod`.

As compared to the network implementation that was used [as a basis](https://github.com/jlubo/arbor_network_consolidation), simulations here are not split into different phases, and always the full dynamics are calculated.

The following bash script files can be run to reproduce the results presented in the related paper mentioned above:
 * `run_smallnet2_STET` 
   - Reproduces the classical strong tetanus (STET) protocol eliciting early- and late-phase long-term potentiation. The presynaptic neuron spikes in a Poissonian manner, thereby stimulating the postsynaptic site to induce plasticity.
 * `run_smallnet2_WTET`
   - Reproduces the classical weak tetanus (WTET) protocol eliciting early-phase long-term potentiation. The presynaptic neuron spikes in a Poissonian manner, thereby stimulating the postsynaptic site to induce plasticity.
 * `run_smallnet2_SLFS` 
   - Reproduces the classical strong low-frequency protocol (SLFS) eliciting early- and late-phase long-term depression. The presynaptic neuron spikes in a Poissonian manner, thereby stimulating the postsynaptic site to induce plasticity.
 * `run_smallnet2_WLFS`
   - Reproduces the classical weak low-frequency protocol (WLFS) eliciting early-phase long-term depression. The presynaptic neuron spikes in a Poissonian manner, thereby stimulating the postsynaptic site to induce plasticity.
 * `run_twoinputs_StrongBeforeWeak`
   - Reproduces an protocol where two synapses are stimulated in a temporally separated way. First, one synapse receives an STET stimulus, then, 1 hour later, the other synapse receives a WTET stimulus. 

Note that the other scripts that are provided can be used for experimenting with other paradigms (see [here](https://github.com/jlubo/arbor_network_consolidation) for more information).

### Tests
Integration tests are defined in `test_arborNetworkConsolidation.py` and can be run via the bash script file `run_tests`.

### Arbor installation
The latest version of the code has been tested with the Arbor development version [v0.10.1-dev-b8b768d](https://github.com/arbor-sim/arbor/commit/b8b768d6aed3aa1e72b91912753d98bbc17fb44c). Use this version if you want to be sure that everything runs correctly.

Previous versions of the code have also been tested with the relase version [v0.10.0](https://github.com/arbor-sim/arbor/releases/v0.10.0).

You can, most conveniently, install the latest Arbor release version via
```
python3 -m pip install arbor
```

To install a specific Arbor version from source code (with SIMD support to accelerate the execution), you can run the following (gcc/g++ v13 are recommended):
```
git clone --recursive https://github.com/arbor-sim/arbor/ arbor_source_repo
mkdir arbor_source_repo/build && cd arbor_source_repo/build
git checkout b8b768d6aed3aa1e72b91912753d98bbc17fb44c -b arbor_v0.10.1-dev-b8b768d
CC=gcc-13 CXX=g++-13 cmake -DARB_WITH_PYTHON=ON -DARB_USE_BUNDLED_LIBS=ON -DARB_VECTORIZE=ON -DCMAKE_INSTALL_PREFIX=$(readlink -f ~/arbor_v0.10.1-dev-b8b768d-simd) -DPYTHON_EXECUTABLE:FILEPATH=`which python3.10` -S .. -B .
#make tests && ./bin/unit # optionally: testing
make install
```
You may also take this shortcut with `pip`:
```
CMAKE_ARGS="-DARB_VECTORIZE=ON" python3 -m pip install ./arbor_source_repo
```

#### Environment setting

You can use the script `set_arbor_env` (or `set_arbor_env_*`) to set the environment variables for your Arbor installation. You can then build the custom catalogue of mechanisms by running `build_catalogue` (or `build_catalogue_*`). Such a script is run automatically by any run script provided here and needs to be adapted if you use a different Arbor installation.

### Further dependencies
Further package dependencies:
 * `matplotlib`
 * `numpy`
 * `pytest`
 * `pytest-cov`
 * `coverage`

You can install them, for example, via `python3 -m pip install <name-of-package>` (if necessary, upgrade them via `python3 -m pip install -U <name-of-package>`).
