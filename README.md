# Qutrit tomography under readout noise

**Can more measurements compensate for a miscalibrated detector?** In this simulation, increasing the shot budget reduces random error. A systematic offset persists if the reconstruction ignores readout errors.

![Mean trace distance by shot budget and readout correction](comparison.svg)

[Reconstruction](tomography.py) · [Monte Carlo results](results.csv) · [Unit tests](test_tomography.py)

## Experiment

The target is a nearly pure three-level state with 3% maximally mixed noise. Each measurement reports the wrong outcome with probability 0.08, split equally between the other two outcomes. Each estimator sees **the same counts** in each of 200 independent trials per budget, with seed 42.

1. Measure four mutually unbiased bases, each with three outcomes. The projectors span the nine-dimensional operator space.
2. Normalize counts by basis. For the calibrated estimate, solve the three-outcome readout system before linear inversion.
3. Sum the projectors weighted by their inferred probabilities and subtract the identity. Project eigenvalues onto the unit simplex for a positive semidefinite, trace-one estimate.
4. Report half the trace norm of the error. The paired gain is the uncorrected distance minus the calibrated distance.

At **5,000 shots per basis**, mean trace distance falls from **0.0789 to 0.0166** with calibration. The mean paired gain is 0.0622 with Monte Carlo standard error 0.00048. At 50 shots per basis, 97.5% of calibrated inversions have a negative eigenvalue before projection.

## Run locally

Use Python 3.12 in a virtual environment.

    python -m pip install -r requirements.txt
    python -m unittest -v
    python tomography.py
    python plot.py

The CSV and plot are regenerated in the working directory. For your own counts, pass a 4 × 3 array to physical(inverse(counts, error=0.08)) in the basis order defined by design().

## Limits and related research

The detector matrix is known exactly here. Inverting a poorly estimated or nearly singular matrix can amplify noise. The Monte Carlo uncertainty covers repeated counts for one fixed target only. This is a standalone simulation with a spectral projection estimator. My [NV-spin tomography preprint](https://arxiv.org/abs/2603.03049) studies a different two-qubit setting.
