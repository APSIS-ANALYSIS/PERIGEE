#ifndef VIS_TOOLS_HPP
#define VIS_TOOLS_HPP
// ==================================================================
// Vis_Tools.hpp
//
// This is a set of visualization tools. The original version of these
// tools are written in VTK_Writer class. We separate these tools from
// the VTK_Writer because (1) these tools are logically independent 
// from the data in VTK_Writer; (2) these tools can be reused in other
// VTK_Writers, such as the VTK_Writer_VTK, VTK_Writer_Solids, etc.
//
// This set of tools have a namespace VIS_T.
//
// It is built based on the VTK library.
//
// Date: July 12 2016
// ==================================================================
#include "FEAElement.hpp"
#include "HDF5_Tools.hpp"

#include "vtkPointData.h"
#include "vtkCellData.h"
#include "vtkQuad.h"
#include "vtkHexahedron.h"
#include "vtkTetra.h"
#include "vtkQuadraticTetra.h"
#include "vtkTriQuadraticHexahedron.h"
#include "vtkUnstructuredGrid.h"
#include "vtkUnstructuredGridWriter.h"
#include "vtkXMLUnstructuredGridWriter.h"

#include "petscvec.h"

namespace VIS_T
{
  // ================================================================
  // The 1st set of tools contains
  //    --- writeGridObject      ===> vtu/vtk
  //    --- writepvtuFile        ===> pvtu
  //    --- writepvdFile_Init    ===> pvd
  //    --- writepvdFile         ===> pvd
  //    --- writeVisFile         ===> write vtu/vtk, pvtu, pvd 
  // ================================================================
  // ----------------------------------------------------------------
  // ! WriteGridObject : Given the girdData that carries the 
  //   visualization infomation, this function writes the vtu/vtk
  //   files on disk. The file name will be 
  //              baseName_pxxxx.vtk/vtu
  //   where xxxx is the rank of the CPU.
  //   If ixXML flag is false, this function will write vtk file.
  // ----------------------------------------------------------------
  void writeGridObject( vtkUnstructuredGrid * gridData,
      const std::string &baseName, int rank, bool isXML );
  
  // ----------------------------------------------------------------
  // ! writepvtuFile : write the pvtu file that organize all vtu files
  //   with name: baseName.pvtu
  //   This function will check if isXML == true && size > 1.
  //   The pvtu file will be written by the proc 0.
  // ----------------------------------------------------------------
  void writepvtuFile( vtkUnstructuredGrid * gridData,
      const std::string &baseName, int rank, int size, bool isXML );

  // ----------------------------------------------------------------
  // ! writepvdFile_Init : write the top lines of pvd file.
  //   If the baseName.pvd file does not exist, this function will
  //   be called to generate a baseName.pvd file with initialization
  //   lines.
  // ----------------------------------------------------------------
  void writepvdFile_Init( const std::string &pvdFName );

  // ----------------------------------------------------------------
  // ! writepvdFile : If baseName.pvd does not exist, the writepvdFile_Init
  //   will be called to generate a pvd file. Then the pvtu/vtu files
  //   will be listed with corresponding time info. 
  //   This function will work if isXML == ture && rank == 0 (size does
  //   not have to be greater than 1).
  // ----------------------------------------------------------------
  void writepvdFile( const std::string &baseName,
      const std::string &pre_pvtuname,
      int rank, int size, double sol_time, bool isXML );

  // ----------------------------------------------------------------
  // ! writeVisFile : Given the vtkUnstructuredGrid data is completed,
  //   this function is a driver that will call 
  //                   writeGridObject
  //                   writepvtuFile
  //                   writepvdFile
  //   to write all files.
  //   \para girdData : the prepared vtkGrid data
  //   \para baseName : the base name for the vis output (e.g. SOL_)
  //   \para pre_pvtuname : the pvtu's name (e.g. SOL_9xxxxxxxx)
  //   \para rank  : MPI rank
  //   \para size  : MPI size
  //   \para sol_time : the actual time to be written
  //   \para ixXML : flag for vtk/vtu choice
  // ----------------------------------------------------------------
  void writeVisFile( vtkUnstructuredGrid * gridData, 
      const std::string &baseName, const std::string &pre_pvtuname,
      int rank, int size, double sol_time, bool isXML );


  // ================================================================
  // The 2nd set of tools contains 
  //    --- setHexelem      ===> Insert vtkHexahedron to gird
  // ================================================================
  // ----------------------------------------------------------------
  // ! setHexelem: build Hexahedron element connectivity with the
  //   vtkPoints.  There are 8 points in this element.
  //   \para ptoffset: offset for this element
  //   \gridData: the Grid object that stores the connectivity
  //   Note: this simply set up a single Hex element without node sharing
  //   with any adjacent element. Visualization with this is like plotting
  //   on discontinuous element, which could be heavy for memory.
  // ----------------------------------------------------------------
  void setHexelem( int ptoffset, vtkUnstructuredGrid * gridData );

  // ----------------------------------------------------------------
  // ! setHexelem: build Hexahedron element connectivity using the
  //   specified point index.
  // ----------------------------------------------------------------
  void setHexelem( int ptid0, int ptid1, int ptid2, int ptid3,
      int ptid4, int ptid5, int ptid6, int ptid7,
      vtkUnstructuredGrid * gridData );

  // ----------------------------------------------------------------
  // ! setTriQuadHexelem: build triquadratic Hex element connectivity
  //   with the vtkPoints.  There are 27 points in this element.
  //   \para ptoffset: offset for this element
  //   \gridData: the Grid object that stores the connectivity
  //   Note: this simply set up a single Hex element without node sharing
  //   with any adjacent element. Visualization with this is like plotting
  //   on discontinuous element, which could be heavy for memory.
  // ----------------------------------------------------------------
  void setTriQuadHexelem( int ptoffset, vtkUnstructuredGrid * gridData );

  // ----------------------------------------------------------------
  // ! setTriQuadHexelem: build triquadratic Hex element connectivity
  //   using the specified point index.
  // ----------------------------------------------------------------
  void setTriQuadHexelem( int ptid0, int ptid1, int ptid2, int ptid3,
      int ptid4, int ptid5, int ptid6, int ptid7,
      int ptid8, int ptid9, int ptid10, int ptid11,
      int ptid12, int ptid13, int ptid14, int ptid15,
      int ptid16, int ptid17, int ptid18, int ptid19,
      int ptid20, int ptid21, int ptid22, int ptid23,
      int ptid24, int ptid25, int ptid26, vtkUnstructuredGrid * gridData );
 
  // ----------------------------------------------------------------
  // ! setTetraelem: build Tetra element connectivity with vtkPoints
  //   in element. There are 4 points in this element.
  //   \para ptoffset: the offset for this element
  //   \para gridData: the Grid object that stores the connectivity
  //   Note: this simply set up a single Tet element without node sharing
  //   with any adjacent element. Visualization with this is like plotting
  //   on discontinuous element, which could be heavy for memory.
  // ----------------------------------------------------------------
  void setTetraelem( int ptoffset, vtkUnstructuredGrid * gridData );

  // ----------------------------------------------------------------
  // ! setTetraelem: build Tetra element connectivity using the specified
  //   point index.
  // ----------------------------------------------------------------
  void setTetraelem( int ptid0, int ptid1, int ptid2, int ptid3,
      vtkUnstructuredGrid * gridData );

  // ----------------------------------------------------------------
  // ! setQuadTetraelem: build quadratic Tetra element connectivity
  //   with the vtkPoints. There are 10 points in the element.
  //   \para ptoffset: the offset for this element
  //   \para gridData: the Grid object that stores the connectivity
  //   Note: this simply set up a single Tet element without node sharing
  //   with any adjacent element. Visualization with this is like plotting
  //   on discontinuous element, which could be heavy for memory.
  // ----------------------------------------------------------------
  void setQuadTetraelem( int ptoffset, vtkUnstructuredGrid * gridData );

  // ----------------------------------------------------------------
  // ! setQuadTetraelem: build quadratic Tetra element connectivity 
  //   using the specified point index.
  // ----------------------------------------------------------------
  void setQuadTetraelem( int ptid0, int ptid1, int ptid2, int ptid3,
      int ptid4, int ptid5, int ptid6, int ptid7,
      int ptid8, int ptid9, vtkUnstructuredGrid * gridData );

  // ================================================================
  // The 3rd set of tools contain
  //    --- read_epart     ===> Read epart.h5
  // ================================================================
  // --------------------------------------------------------------
  // ! read_epart: read the element partition file, usually named as
  //               "epart.h5"
  // \para epart_file: epart.h5, i.e., the element partition from 
  //                   analysis code's preprocessor
  // \para esize: the total element, should be read from global info
  // \output elem_part: the int array with size esize, is the "part" in
  //                    "epart.h5". Users are responsible for allocating
  //                    the array with size esize, and deleting it after
  //                    usage.
  // --------------------------------------------------------------
  std::vector<int> read_epart( const std::string &epart_file, int esize );

  // ------------------------------------------------------------------------
  // ! readPETSc_vec: read a PETSc vector into memory as a double array
  //
  // Note: this function is rarely used alone, since the solution vector usually
  // needs to be renumbered based on the nodemap.
  // ------------------------------------------------------------------------
  std::vector<double> readPETSc_vec( const std::string &solution_file_name );
  
  // ------------------------------------------------------------------------
  // ! readPETSc_vec: read a PETSc vector into memory as a
  //   double array, and map the solution to the correct location based
  //   on the given nodemap.
  // \para nodemap: the mapping from local node index to global node
  //                 index.
  // \para vec_size: the total length of the PETSc vector. This is used
  //                   to check the correcness of the reading.
  // \para in_dof: the dof per node for the solution vector.
  // Note: the length of nodemap * in_dof should be equal to vec_size.
  // ------------------------------------------------------------------------
  std::vector<double> readPETSc_vec( const std::string &solution_file_name,
      const std::vector<int> &nodemap,
      int in_dof );
}

#endif
