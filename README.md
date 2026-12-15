# IgAse-IgA2 AlphaFold3 Modelling

This repository contains analysis scripts supporting the publication: _A “knob-in-hole” gate in the antibody CH1 domain underlies subclass-independent IgA hinge cleavage by the commensal metallopeptidase IgAse_, adding some additional metrics and plots to the original paper.
Initially, the metrics reported in the paper were: `pTM`, per chain and total `ipTM` and `ipSAE`, `TM score`, `Ligand RMSD` and `atom-atom distances`.
Here, we extend the work by adding `DockQ` and `pyDock total energy` and correlating a few of all metrics, plus an extended analysis of the `ipSAE` metric with different distance cutoffs and the presence of metals in the complexes.

![Header Image](./header.png)

## Software Requirements

| Script | Software requirements |
| --- | --- |
| [parallel_DockQ.py](./parallel_DockQ.py) | DockQ |
| [parallel_ipSAE_1.py](./parallel_ipSAE_1.py) | ipSAE.py, pandas, NumPy |
| [parallel_ipSAE_2.py](./parallel_ipSAE_2.py) | ipSAE2, pandas |
| [pydock_energies.ipynb](./pydock_energies.ipynb) | NumPy, Matplotlib, gemmi, DockQ, pyDock3 |
| [scores-ICVV.ipynb](./scores-ICVV.ipynb) | NumPy, Matplotlib, ipSAE.py, USalign |
| [superimposition-ICVV.ipynb](./superimposition-ICVV.ipynb) | NumPy, Matplotlib, SciPy, ProDy |

## Repository Structure

```text
├── README.md
├── parallel_DockQ.py           # Parallelized DockQ calculation for multiple models
├── parallel_ipSAE_1.py         # Parallelized ipSAE calculation for multiple models
├── parallel_ipSAE_2.py         # Parallelized ipSAE2 calculation for multiple models
├── scores-ICVV.ipynb           # Notebook for plotting and analyzing scores
├── superimposition-ICVV.ipynb  # Notebook for superimposing models and calculating RMSD
├── pydock_energies.ipynb       # Notebook for calculating pyDock3 energies
├── AF3S_with_DockQ_z_scores.csv
└── plots/
```

## Results

Here, we provide the results of the original paper, as well as the additional metrics and plots generated in this repository.

- **AlphaFold3 metrics:** Initially, the original paper reported `pTM`, `ipTM` and `ipSAE` from PAE matrices, and included `TM score`, `Ligand RMSD` and `atom-atom distances` to evaluate the structural quality of the models. We have included the original plots for reference.

![AF3S_cluster_score_distributions](./plots/AF3S_cluster_score_distributions.png)

- **pyDock3:** We have included the calculation of the pyDock3 `total energy` for the 500 models and tried to correlate it with AlphaFold3 and structural metrics.

<p align="center">
  <img src="./plots/AF3_energies_per_cluster_2.png" alt="pyDock3_energies" width="20%" />
</p>

- **DockQ:** While the original paper only reported the TM-scores of the AlphaFold3 models agains the _recognition_ and _precatalytic_ complexes, we have now included the `DockQ` (plus `iRMSD` and `LRMSD`) for interface evaluation.

![DockQ_distribution](./plots/DockQ_distribution.png)

- **ipSAE1:** We have included a range of 7-15 Å for the distance cutoffs for `ipSAE1` and compared with the original 10 Å cutoff for the pairs of chains A-B, A-C, and B-C.

![ipSAE1_max_multiple_cutoffs_pair_A-B](./plots/ipSAE_max_multiple_cutoffs_A-B.png)

- **ipSAE2:** We have extended the `ipSAE1` analysis with the updated `ipSAE2` script, which takes into account the presence of nucleic acids, ligands, and metals in the complexes. We also show the `iPAE` scores per pair.

<p align="center">
  <img src="./plots/AF3S_Zn_scores_distributions.png" alt="AF3S_Zn_scores_distributions" width="40%" />
</p>

<p align="center">
  <img src="./plots/ipSAE2_max_default-default_A-D.png" alt="ipSAE2 max default-default A-D" width="20%" />
  <img src="./plots/ipSAE2_max_default-default_A-E.png" alt="ipSAE2 max default-default A-E" width="20%" />
</p>

![ipAE_max_default-default_multiple-pairs](./plots/ipAE_max_default-default_multiple-pairs.png)

## Reference

If you use any scripts from this repository in your research, or the original results of the paper, please cite the original publication:

```bibtex
@article{larrota2026pnas,
    title = {A “knob-in-hole” gate in the antibody CH1 domain underlies subclass-independent IgA hinge cleavage by the commensal metallopeptidase IgAse},
    author = {Ramírez-Larrota, Juan Sebastián  and Arasa Estivill, Guillem and 
    López-Martín, Mario and Effantin, Gregory and Gragera, Marcos and Sánchez Sorzano, Carlos Óscar and 
    Marcos, Enrique and Eckhard, Ulrich and Gomis-Rüth, Francesc Xavier},
    journal = {Proceedings of the National Academy of Sciences},
    doi = {10.1073/pnas.2626241123},
    year = {2026}
}
```

Original scripts and data can be found in the [original Zenodo repository](https://zenodo.org/records/22232524).

## Acknowledgements

This extended work was done by [Guillem Arasa](https://github.com/guillemares) from the [Synthetic Structural Biology group](https://ibmb.csic.es/en/department-of-structural-and-molecular-biology/synthetic-structural-biology/) at IBMB-CSIC, supported by a Conexión BCB grant during a short mobility program in collaboration with the [Model3DBio group](https://model3dbio.csic.es/) at ICVV-CSIC, led by Dr. Juan Fernández-Recio.
