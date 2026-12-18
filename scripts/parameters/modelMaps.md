---
layout: default
title: Model maps
nav_order: 3
---

# Model maps

Interactive maps of the reference models in
[`parameters/reference`](https://github.com/galacticusorg/galacticus/tree/master/parameters/reference). Each shows every
object the model is made of: those its parameter file names, the class defaults it leaves unstated, the node components, and
which object uses which. Select an object to see its parameters, the objects it uses and those which use it, with links to
its documentation and source.

* [Milky Way model](milkyWay.html): [`parameters/reference/milkyWay.xml`](https://github.com/galacticusorg/galacticus/blob/master/parameters/reference/milkyWay.xml)
* [Dark matter-only subhalos](darkMatterOnlySubHalos.html): [`parameters/reference/darkMatterOnlySubHalos.xml`](https://github.com/galacticusorg/galacticus/blob/master/parameters/reference/darkMatterOnlySubHalos.xml)

The maps are made from the source code of the latest commit to `master`, by `scripts/parameters/parametersGraph.py`,
without running the models. To map any other model, see
[Mapping the Structure of a Model](https://galacticus.readthedocs.io/en/latest/manuals/user-guide/advanced.html#mapping-the-structure-of-a-model).
