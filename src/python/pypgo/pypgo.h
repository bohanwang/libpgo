#pragma once

#include "pgo_c.h"

// Python-side wrappers around C API handles. They do not own the handle:
// the matching destroy_* function frees it and resets "handle" to nullptr,
// and every binding rejects a null handle with ValueError.

struct TetMeshGeo
{
  TetMeshGeo():
    handle(nullptr) {}

  TetMeshGeo(pgoTetMeshGeoStructHandle h):
    handle(h) {}

  pgoTetMeshGeoStructHandle handle;
};

struct TriMeshGeo
{
  TriMeshGeo():
    handle(nullptr) {}

  TriMeshGeo(pgoTriMeshGeoStructHandle h):
    handle(h) {}

  pgoTriMeshGeoStructHandle handle;
};

struct TetMesh
{
  TetMesh():
    handle(nullptr) {}

  TetMesh(pgoTetMeshStructHandle h):
    handle(h) {}

  pgoTetMeshStructHandle handle;
};

struct SmoothRSEnergy
{
  SmoothRSEnergy():
    handle(nullptr) {}

  SmoothRSEnergy(pgoSmoothRSEnergyStructHandle h, int numDOFs_ = 0):
    handle(h), numDOFs(numDOFs_) {}

  pgoSmoothRSEnergyStructHandle handle;
  int numDOFs = 0;  // length of the x vector the energy takes (3 x #vertices)
};

struct SparseMatrix
{
  SparseMatrix():
    handle(nullptr) {}

  SparseMatrix(pgoSparseMatrixStructHandle h):
    handle(h) {}

  pgoSparseMatrixStructHandle handle;
};

