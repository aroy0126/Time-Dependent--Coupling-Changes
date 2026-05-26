# Time-Dependent-Coupling-Changes

This repository contains the code used to generate the results presented in Roy & Jackson (2026), which continues the research established by Materna et al. (2019) regarding dynamically triggered coupling changes on the Southern Cascadia megathrust. The study focuses on identifying and modeling abrupt Global Navigation Satellite System (GNSS) velocity changes near the Mendocino Triple Junction that coincide with regional Mw > 6.5 earthquakes.

Code Overview
This code is made available without any promise of user-friendliness.

velocityMap.m: This script models GNSS position time series as a superposition of different signals following Equation (1) in the main text. Following the methodology of the foundational study, this includes correcting for coseismic offsets, seasonal loading, and episodic tremor and slip (ETS) events to isolate spatially coherent velocity changes. The input station datasets are stored in MATLAB structures and can be downloaded from the Pacific Northwest Geodetic Array (PANGA).

slip_rate_inversion.m: This script performs the inversion of GNSS velocity changes to estimate changes in slip rate (or coupling) on the plate interface. The inversion utilizes a triangular mesh approximation of the subduction interface geometry.

The inversion requires Green's Functions, which were not computed specifically for this repository. In alignment with the methods of the 2019 study, these functions were calculated using PyLith finite element software and assume a 3D model of heterogeneous elastic properties.
