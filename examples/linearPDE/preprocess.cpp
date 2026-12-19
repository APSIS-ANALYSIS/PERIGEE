// ============================================================================
// preprocess.cpp
//
// This is a preprocessing driver for handling linear differential equations.
//
// Author: Xinhai Yue
// ============================================================================
#include "Timer.hpp"
#include "IEN_FEM.hpp"
#include "VTK_Tools.hpp"
#include "Global_Part_METIS.hpp"
#include "Global_Part_Serial.hpp"
#include "HDF5_Writer.hpp"
#include "NodalBC.hpp"
#include "ElemBC_3D.hpp"
#include "Part_FEM.hpp"
#include "NBC_Partition.hpp"
#include "EBC_Partition.hpp"
#include "yaml-cpp/yaml.h"

int main( int argc, char *argv[] )
{
  // Print OpenMP information and set the number of threads
  SYS_T::print_omp_info();
  SYS_T::set_omp_num_threads();

  SYS_T::execute("rm -rf preprocessor_cmd.h5");
  SYS_T::execute("rm -rf apart");
  SYS_T::execute("mkdir apart");

  const std::string yaml_file("preprocess.yml");
  SYS_T::file_check(yaml_file);
  std::cout << yaml_file << " found.\n";

  YAML::Node paras = YAML::LoadFile(yaml_file);

  const int cpu_size             = paras["cpu_size"].as<int>();
  const int in_ncommon           = paras["in_ncommon"].as<int>();
  const std::string elemType_str = paras["elem_type"].as<std::string>();
  const int dofNum               = paras["dof_num"].as<int>();
  const int dofMat               = paras["dof_mat"].as<int>();
  const bool isDualGraph         = paras["is_dualgraph"].as<bool>();
  const std::string geo_file     = paras["geo_file"].as<std::string>();
  const std::string part_file    = paras["part_file"].as<std::string>();
  const auto neu_list = paras["Neumann"].as<std::vector<std::string>>();
  const auto dir_list =
      paras["Dirichlet"].as<std::vector<std::vector<std::string>>>();
  const FEType elemType = FE_T::to_FEType(elemType_str);

  if( elemType != FEType::Tet4 && elemType != FEType::Tet10 &&
      elemType != FEType::Hex8 && elemType != FEType::Hex27 )
  {
    SYS_T::print_fatal("Error: unknown element type %s.\n",
        elemType_str.c_str());
  }

  SYS_T::file_check(geo_file);

  // Check that each matrix DOF has a Dirichlet file list
  const int num_dir_lists = VEC_T::get_size(dir_list);
  SYS_T::print_fatal_if(num_dir_lists != dofMat,
      "Error: expected %d Dirichlet file lists, got %d.\n",
      dofMat, num_dir_lists);

  for( const auto &files : dir_list )
  {
    for( const auto &file : files )
    {
      SYS_T::file_check(file);
    }
  }

  for( const auto &file : neu_list )
  {
    SYS_T::file_check(file);
  }

  std::cout << "========== Preprocess Settings ==========\n"
            << "  elem_type:    " << elemType_str << '\n'
            << "  geo_file:     " << geo_file << '\n'
            << "  part_file:    " << part_file << '\n'
            << "  cpu_size:     " << cpu_size << '\n'
            << "  dof_num:      " << dofNum << '\n'
            << "  dof_mat:      " << dofMat << '\n'
            << "  in_ncommon:   " << in_ncommon << '\n'
            << "  is_dualgraph: " << (isDualGraph ? "true" : "false") << '\n';

  std::cout << "===== Dirichlet Boundary Conditions =====\n";
  for( int ii = 0; ii < num_dir_lists; ++ii )
  {
    std::cout << "  DOF " << ii << ":\n";
    for( const auto &file : dir_list[ii] )
    {
      std::cout << "    " << file << '\n';
    }
  }

  std::cout << "====== Neumann Boundary Conditions ======\n";
  for( const auto &file : neu_list )
  {
    std::cout << "    " << file << '\n';
  }
  std::cout << "=========================================\n";

  // Record the problem settings in preprocessor_cmd.h5
  HDF5_Writer *cmdh5w = new HDF5_Writer("preprocessor_cmd.h5");

  cmdh5w->write_intScalar("cpu_size", cpu_size);
  cmdh5w->write_intScalar("in_ncommon", in_ncommon);
  cmdh5w->write_string("elemType", elemType_str);
  cmdh5w->write_string("geo_file", geo_file);
  cmdh5w->write_string("part_file", part_file);
  cmdh5w->write_intScalar("dof_num", dofNum);
  cmdh5w->write_intScalar("dof_mat", dofMat);

  delete cmdh5w;

  // Read the volumetric mesh
  int nFunc, nElem;
  std::vector<int> vecIEN;
  std::vector<double> ctrlPts;

  VTK_T::read_vtu_grid(geo_file, nFunc, nElem, ctrlPts, vecIEN);

  auto IEN = SYS_T::make_unique<IEN_FEM>(nElem, std::move(vecIEN));
  const int nLocBas = FE_T::to_nLocBas(elemType);

  SYS_T::print_fatal_if(IEN->get_nLocBas() != nLocBas,
      "Error: expected %d nodes per element, got %d from the mesh.\n",
      nLocBas, IEN->get_nLocBas());

  // Partition the mesh
  std::unique_ptr<IGlobal_Part> global_part = nullptr;
  if( cpu_size > 1 )
  {
    global_part = SYS_T::make_unique<Global_Part_METIS>(cpu_size, in_ncommon,
        isDualGraph, nElem, nFunc, nLocBas, IEN.get());
  }
  else if( cpu_size == 1 )
  {
    global_part = SYS_T::make_unique<Global_Part_Serial>(nElem, nFunc);
  }
  else
  {
    SYS_T::print_fatal("Error: invalid cpu_size %d.\n", cpu_size);
  }

  // Generate the new nodal numbering
  auto mnindex = SYS_T::make_unique<Map_Node_Index>(global_part.get(),
      cpu_size, nFunc);
  mnindex->write_hdf5("node_mapping");

  // Set up Dirichlet boundary conditions by matrix DOF
  std::vector<std::unique_ptr<INodalBC>> NBC_list;
  NBC_list.reserve(dir_list.size());
  for( const auto &files : dir_list )
  {
    NBC_list.push_back(SYS_T::make_unique<NodalBC>(files, nFunc));
  }

  // Orient Neumann boundary faces for outward normal calculations
  auto ebc = SYS_T::make_unique<ElemBC_3D>(neu_list, elemType);
  ebc->resetSurIEN_outwardnormal(IEN.get());

  std::vector<int> list_nlocalnode, list_nghostnode, list_ntotalnode,
      list_nbadnode;
  std::vector<double> list_ratio_g2l;
  int sum_nghostnode = 0;

  for( int proc_rank = 0; proc_rank < cpu_size; ++proc_rank )
  {
    SYS_T::Timer timer;
    timer.Start();

    auto part = SYS_T::make_unique<Part_FEM>(nElem, nFunc, nLocBas,
        global_part.get(), mnindex.get(), IEN.get(), ctrlPts, proc_rank,
        cpu_size, elemType, Field_Property(0, dofMat, true, "linearPDE"));

    part->print_part_loadbalance_edgecut();
    timer.Stop();
    std::cout << "-- proc " << proc_rank << " Time taken: "
              << timer.get_sec() << " sec.\n";

    // Write the mesh partition and its boundary conditions
    part->write(part_file);

    auto nbcpart = SYS_T::make_unique<NBC_Partition>(part.get(),
        mnindex.get(), NBC_list);
    nbcpart->write_hdf5(part_file);

    auto ebcpart = SYS_T::make_unique<EBC_Partition>(part.get(),
        mnindex.get(), ebc.get());
    ebcpart->write_hdf5(part_file);

    // Collect partition statistics
    list_nlocalnode.push_back(part->get_nlocalnode());
    list_nghostnode.push_back(part->get_nghostnode());
    list_ntotalnode.push_back(part->get_ntotalnode());
    list_nbadnode.push_back(part->get_nbadnode());
    list_ratio_g2l.push_back(static_cast<double>(part->get_nghostnode()) /
        part->get_nlocalnode());

    sum_nghostnode += part->get_nghostnode();
  }

  const int maxpart_nlocalnode = VEC_T::max(list_nlocalnode);
  const int minpart_nlocalnode = VEC_T::min(list_nlocalnode);

  std::cout << "\n========= Mesh Partition Quality ========\n"
            << "  Maximum ghost / local ratio: " << VEC_T::max(list_ratio_g2l)
            << '\n'
            << "  Minimum ghost / local ratio: " << VEC_T::min(list_ratio_g2l)
            << '\n'
            << "  Total ghost nodes:           " << sum_nghostnode << '\n'
            << "  Maximum bad nodes:           " << VEC_T::max(list_nbadnode)
            << '\n'
            << "  Maximum local nodes:         " << maxpart_nlocalnode << '\n'
            << "  Minimum local nodes:         " << minpart_nlocalnode << '\n'
            << "  Max / min local node ratio:  "
            << static_cast<double>(maxpart_nlocalnode) / minpart_nlocalnode
            << '\n'
            << "=========================================\n";

  return EXIT_SUCCESS;
}

// EOF
