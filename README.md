# Protein Topology Analysis · 蛋白质静态拓扑分析

A standalone extraction of the coordinate-geometry portion of a protein knot research project. It measures the distance between the endpoints of an existing coordinate path and estimates the Gauss linking number for a pair of disjoint closed paths. The included demonstration constructs synthetic circles in memory.

```sh
python -m pip install -r requirements.txt
python geometry.py
```

For endpoint distance, pass a UTF-8 CSV with `x,y,z` columns to `python geometry.py curve.csv`. To estimate linking, use `python geometry.py first.csv --second second.csv` with two disjoint closed curves and repeat each first vertex at the end. The linking estimate uses midpoint quadrature. Its sign depends on curve orientation and its numerical accuracy depends on sampling density. Validate that the curves are disjoint before interpreting the result.

The endpoint-distance and Gauss linking calculations were adapted from the local SALAD analysis utilities. Attribution appears in `NOTICE` and the Apache license appears in `LICENSE`.
