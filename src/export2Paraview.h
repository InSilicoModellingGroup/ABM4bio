// =============================================================================
//
//   Copyright (C) 2020-2024 Vasileios Vavourakis (vasvav@gmail.com)
//   All Rights Reserved.
//
//   Licensed under the GNU General Public License v3.0 (the "License").
//   See the LICENSE file provided in this project details the License.
//   You cannot use this file except in compliance with the License.
//
// =============================================================================

// =============================================================================
#ifndef _export2Paraview_H_
#define _export2Paraview_H_
// =============================================================================
#ifdef FMT
#  error "something went wrong with this macro!"
#else
#define FMT_(_value_) \
  std::left << std::showpoint << std::scientific << std::setprecision(6) \
  << (_value_)
#endif
// =============================================================================
inline
void save_cell_data(bdm::Simulation& sim, const int time)
{
  // access BioDynaMo's resource manager
  auto* rm = sim.GetResourceManager();
  //
  const std::string fname = params.get<std::string>("output_directory")
                          + "/" + params.get<std::string>("simulation_title")
                          + "/cells." + std::to_string(time) + ".vtu";
  //
  const bool simplify_output = params.get<bool>("simplify_output");
  //
  unsigned int n_VTK_points = 0;
  unsigned int n_VTK_cells = 0;
  //
  // iterate for the number of biological cells in the simulation,
  // where each biological cell will correspond to one (nodal) point
  rm->ForEachAgent([&] (bdm::Agent* a) {
    if (auto* cell = dynamic_cast<bdm::BiologicalCell*>(a))
      {
        ++n_VTK_points;
      }
  });
  // then each biological cell will correspond to one
  // (VTK-based) cell, so that point cloud will consist
  // of a list of VTK_VERTEX cells
  n_VTK_cells = n_VTK_points;
  //
  // create the output VTU file
  std::ofstream fout(fname);
  ASSERT_(fout.good(),"file \""+fname+"\" cannot be accessed");
  //
  fout << "<?xml version=\"1.0\"?>" << std::endl;
  fout << "<VTKFile type=\"UnstructuredGrid\" version=\"0.1\" byte_order=\"LittleEndian\">" << std::endl;
  fout << "  <UnstructuredGrid>" << std::endl;
  fout << "    <Piece NumberOfPoints=\"" << n_VTK_points << "\" NumberOfCells=\"" << n_VTK_cells << "\">" << std::endl;
  fout << "      <Points>" << std::endl;
  fout << "        <DataArray type=\"Float64\" NumberOfComponents=\"3\" format=\"ascii\">" << std::endl;
  rm->ForEachAgent([&] (bdm::Agent* a) {
    if (auto* cell = dynamic_cast<bdm::BiologicalCell*>(a))
      {
        const bdm::Double3& vec = cell->GetPosition();
        fout << ' ' << FMT_(vec[0])
             << ' ' << FMT_(vec[1])
             << ' ' << FMT_(vec[2]);
      }
  });
  fout << std::endl
       << "        </DataArray>" << std::endl;
  fout << "      </Points>" << std::endl;
  fout << "      <PointData>" << std::endl;
  fout << "        <DataArray type=\"Int32\" Name=\"phenotype\" NumberOfComponents=\"1\" format=\"ascii\">" << std::endl;
  rm->ForEachAgent([&] (bdm::Agent* a) {
    if (auto* cell = dynamic_cast<bdm::BiologicalCell*>(a))
      {
        fout << ' ' << cell->GetPhenotype();
      }
  });
  fout << std::endl
       << "        </DataArray>" << std::endl;
  fout << "        <DataArray type=\"Int32\" Name=\"phase\" NumberOfComponents=\"1\" format=\"ascii\">" << std::endl;
  rm->ForEachAgent([&] (bdm::Agent* a) {
    if (auto* cell = dynamic_cast<bdm::BiologicalCell*>(a))
      {
        fout << ' ' << cell->GetPhase();
      }
  });
  fout << std::endl
       << "        </DataArray>" << std::endl;
  fout << "        <DataArray type=\"Int32\" Name=\"age\" NumberOfComponents=\"1\" format=\"ascii\">" << std::endl;
  rm->ForEachAgent([&] (bdm::Agent* a) {
    if (auto* cell = dynamic_cast<bdm::BiologicalCell*>(a))
      {
        fout << ' ' << cell->GetAge();
      }
  });
  fout << std::endl
       << "        </DataArray>" << std::endl;
  fout << "        <DataArray type=\"Float64\" Name=\"diameter\" NumberOfComponents=\"1\" format=\"ascii\">" << std::endl;
  rm->ForEachAgent([&] (bdm::Agent* a) {
    if (auto* cell = dynamic_cast<bdm::BiologicalCell*>(a))
      {
        fout << ' ' << FMT_(cell->GetDiameter());
      }
  });
  fout << std::endl
       << "        </DataArray>" << std::endl;
  fout << "        <DataArray type=\"Float64\" Name=\"volume\" NumberOfComponents=\"1\" format=\"ascii\">" << std::endl;
  rm->ForEachAgent([&] (bdm::Agent* a) {
    if (auto* cell = dynamic_cast<bdm::BiologicalCell*>(a))
      {
        fout << ' ' << FMT_(cell->GetVolume());
      }
  });
  fout << std::endl
       << "        </DataArray>" << std::endl;
  fout << "        <DataArray type=\"Float64\" Name=\"trail\" NumberOfComponents=\"1\" format=\"ascii\">" << std::endl;
  rm->ForEachAgent([&] (bdm::Agent* a) {
    if (auto* cell = dynamic_cast<bdm::BiologicalCell*>(a))
      {
        fout << ' ' << FMT_(cell->GetTrail());
      }
  });
  fout << std::endl
       << "        </DataArray>" << std::endl;
  fout << "        <DataArray type=\"Float64\" Name=\"displacement\" NumberOfComponents=\"3\" format=\"ascii\">" << std::endl;
  rm->ForEachAgent([&] (bdm::Agent* a) {
    if (auto* cell = dynamic_cast<bdm::BiologicalCell*>(a))
      {
        fout << ' ' << FMT_(cell->GetDisplacement(0))
             << ' ' << FMT_(cell->GetDisplacement(1))
             << ' ' << FMT_(cell->GetDisplacement(2));
      }
  });
  fout << std::endl
       << "        </DataArray>" << std::endl;
  //++++++++++++++++++++++++
  if ( ! simplify_output ) {
  //++++++++++++++++++++++++
  fout << "        <DataArray type=\"Int32\" Name=\"can_apoptose\" NumberOfComponents=\"1\" format=\"ascii\">" << std::endl;
  rm->ForEachAgent([&] (bdm::Agent* a) {
    if (auto* cell = dynamic_cast<bdm::BiologicalCell*>(a))
      {
        fout << ' ' << static_cast<int>(cell->GetCanApoptose());
      }
  });
  fout << std::endl
       << "        </DataArray>" << std::endl;
  fout << "        <DataArray type=\"Int32\" Name=\"can_grow\" NumberOfComponents=\"1\" format=\"ascii\">" << std::endl;
  rm->ForEachAgent([&] (bdm::Agent* a) {
    if (auto* cell = dynamic_cast<bdm::BiologicalCell*>(a))
      {
        fout << ' ' << static_cast<int>(cell->GetCanGrow());
      }
  });
  fout << std::endl
       << "        </DataArray>" << std::endl;
  fout << "        <DataArray type=\"Int32\" Name=\"can_divide\" NumberOfComponents=\"1\" format=\"ascii\">" << std::endl;
  rm->ForEachAgent([&] (bdm::Agent* a) {
    if (auto* cell = dynamic_cast<bdm::BiologicalCell*>(a))
      {
        fout << ' ' << static_cast<int>(cell->GetCanDivide());
      }
  });
  fout << std::endl
       << "        </DataArray>" << std::endl;
  fout << "        <DataArray type=\"Int32\" Name=\"can_migrate\" NumberOfComponents=\"1\" format=\"ascii\">" << std::endl;
  rm->ForEachAgent([&] (bdm::Agent* a) {
    if (auto* cell = dynamic_cast<bdm::BiologicalCell*>(a))
      {
        fout << ' ' << static_cast<int>(cell->GetCanMigrate());
      }
  });
  fout << std::endl
       << "        </DataArray>" << std::endl;
  fout << "        <DataArray type=\"Int32\" Name=\"can_transform\" NumberOfComponents=\"1\" format=\"ascii\">" << std::endl;
  rm->ForEachAgent([&] (bdm::Agent* a) {
    if (auto* cell = dynamic_cast<bdm::BiologicalCell*>(a))
      {
        fout << ' ' << static_cast<int>(cell->GetCanTransform());
      }
  });
  fout << std::endl
       << "        </DataArray>" << std::endl;
  fout << "        <DataArray type=\"Int32\" Name=\"can_polarize\" NumberOfComponents=\"1\" format=\"ascii\">" << std::endl;
  rm->ForEachAgent([&] (bdm::Agent* a) {
    if (auto* cell = dynamic_cast<bdm::BiologicalCell*>(a))
      {
        fout << ' ' << static_cast<int>(cell->GetCanPolarize());
      }
  });
  fout << std::endl
       << "        </DataArray>" << std::endl;
  fout << "        <DataArray type=\"Int32\" Name=\"can_protrude\" NumberOfComponents=\"1\" format=\"ascii\">" << std::endl;
  rm->ForEachAgent([&] (bdm::Agent* a) {
    if (auto* cell = dynamic_cast<bdm::BiologicalCell*>(a))
      {
        fout << ' ' << static_cast<int>(cell->GetCanProtrude());
      }
  });
  fout << std::endl
       << "        </DataArray>" << std::endl;
  //++++++++++++++++++++++++
  } // ...end if-statement
  //++++++++++++++++++++++++
  fout << "        <DataArray type=\"Int32\" Name=\"n_divisions\" NumberOfComponents=\"1\" format=\"ascii\">" << std::endl;
  rm->ForEachAgent([&] (bdm::Agent* a) {
    if (auto* cell = dynamic_cast<bdm::BiologicalCell*>(a))
      {
        fout << ' ' << cell->GetNumberOfDivisions();
      }
  });
  fout << std::endl
       << "        </DataArray>" << std::endl;
  fout << "        <DataArray type=\"Int32\" Name=\"n_trasformations\" NumberOfComponents=\"1\" format=\"ascii\">" << std::endl;
  rm->ForEachAgent([&] (bdm::Agent* a) {
    if (auto* cell = dynamic_cast<bdm::BiologicalCell*>(a))
      {
        fout << ' ' << cell->GetNumberOfTrasformations();
      }
  });
  fout << std::endl
       << "        </DataArray>" << std::endl;
  fout << "        <DataArray type=\"Int32\" Name=\"n_protrusions\" NumberOfComponents=\"1\" format=\"ascii\">" << std::endl;
  rm->ForEachAgent([&] (bdm::Agent* a) {
    if (auto* cell = dynamic_cast<bdm::BiologicalCell*>(a))
      {
        fout << ' ' << cell->GetNumberOfProtrusions();
      }
  });
  fout << std::endl
       << "        </DataArray>" << std::endl;
  //++++++++++++++++++++++++
  if ( ! simplify_output ) {
  //++++++++++++++++++++++++
  fout << "        <DataArray type=\"Float64\" Name=\"polarize\" NumberOfComponents=\"9\" format=\"ascii\">" << std::endl;
  rm->ForEachAgent([&] (bdm::Agent* a) {
    if (auto* cell = dynamic_cast<bdm::BiologicalCell*>(a))
      {
        fout << ' ' << FMT_(cell->GetPolarization(0,0))
             << ' ' << FMT_(cell->GetPolarization(0,1))
             << ' ' << FMT_(cell->GetPolarization(0,2));
        fout << ' ' << FMT_(cell->GetPolarization(1,0))
             << ' ' << FMT_(cell->GetPolarization(1,1))
             << ' ' << FMT_(cell->GetPolarization(1,2));
        fout << ' ' << FMT_(cell->GetPolarization(2,0))
             << ' ' << FMT_(cell->GetPolarization(2,1))
             << ' ' << FMT_(cell->GetPolarization(2,2));
      }
  });
  fout << std::endl
       << "        </DataArray>" << std::endl;
  //++++++++++++++++++++++++
  } // ...end if-statement
  //++++++++++++++++++++++++
  fout << "        <DataArray type=\"Float64\" Name=\"shape\" NumberOfComponents=\"9\" format=\"ascii\">" << std::endl;
  rm->ForEachAgent([&] (bdm::Agent* a) {
    if (auto* cell = dynamic_cast<bdm::BiologicalCell*>(a))
      {
        const double& r = 0.5*cell->GetDiameter();
        const bdm::Double3x3& pm = cell->GetPolarization();
        fout << ' ' << FMT_(r*pm[0][0])
             << ' ' << FMT_(r*pm[0][1])
             << ' ' << FMT_(r*pm[0][2]);
        fout << ' ' << FMT_(r*pm[1][0])
             << ' ' << FMT_(r*pm[1][1])
             << ' ' << FMT_(r*pm[1][2]);
        fout << ' ' << FMT_(r*pm[2][0])
             << ' ' << FMT_(r*pm[2][1])
             << ' ' << FMT_(r*pm[2][2]);
      }
  });
  fout << std::endl
       << "        </DataArray>" << std::endl;
  if (params.get<int>("regulatory_network/number_of_species/max"))
    {
      const int max_number_of_species =
        params.get<int>("regulatory_network/number_of_species/max");
      const std::string s =
        std::to_string(max_number_of_species);
      //
      fout << "        <DataArray type=\"Float64\" Name=\"reg_net\" NumberOfComponents=\""<<s<<"\" format=\"ascii\">" << std::endl;
      rm->ForEachAgent([&] (bdm::Agent* a) {
        if (auto* cell = dynamic_cast<bdm::BiologicalCell*>(a))
          {
            const int N = cell->SetRegulatoryNetworkData().current_species.size();
            for (int l=0; l<N; l++)
              fout << ' ' << FMT_(cell->SetRegulatoryNetworkData().current_species[l]);
            if (N<max_number_of_species)
              for (int l=N; l<max_number_of_species; l++)
                fout << ' ' << FMT_(0.0);
          }
      });
      fout << std::endl
           << "        </DataArray>" << std::endl;
    }
  fout << "      </PointData>" << std::endl;
  fout << "      <Cells>" << std::endl;
  fout << "        <DataArray type=\"Int32\" Name=\"offsets\" NumberOfComponents=\"1\" format=\"ascii\">" << std::endl;
  int offset = 0;
  for (unsigned int ipnt=0; ipnt<n_VTK_points; ipnt++)
    {
      // VTK_VERTEX
      ++offset;
      fout << ' ' << offset;
    }
  fout << std::endl
       << "        </DataArray>" << std::endl;
  fout << "        <DataArray type=\"Int32\" Name=\"connectivity\" NumberOfComponents=\"1\" format=\"ascii\">" << std::endl;
  for (unsigned int ipnt=0; ipnt<n_VTK_points; ipnt++)
    {
      // VTK_VERTEX
      fout << ' ' << ipnt;
    }
  fout << std::endl
       << "        </DataArray>" << std::endl;
  fout << "        <DataArray type=\"Int32\" Name=\"types\" NumberOfComponents=\"1\" format=\"ascii\">" << std::endl;
  for (unsigned int ipnt=0; ipnt<n_VTK_points; ipnt++)
    {
      // VTK_VERTEX
      fout << ' ' << 1;
    }
  fout << std::endl
       << "        </DataArray>" << std::endl;
  fout << "      </Cells>" << std::endl;
  fout << "    </Piece>" << std::endl;
  fout << "  </UnstructuredGrid>" << std::endl;
  fout << "</VTKFile>" << std::endl;
  // ...end of VTU file
}
// =============================================================================
inline
void save_cell_protrusion_data(bdm::Simulation& sim, const int time)
{
  // access BioDynaMo's resource manager
  auto* rm = sim.GetResourceManager();
  //
  const std::string fname = params.get<std::string>("output_directory")
                          + "/" + params.get<std::string>("simulation_title")
                          + "/cell_protrusions." + std::to_string(time) + ".vtu";
  //
  const bool simplify_output = params.get<bool>("simplify_output");
  //
  unsigned int n_VTK_points = 0;
  unsigned int n_VTK_cells = 0;
  //
  // connectivity for all cell protrusions (line segments)
  std::vector<std::pair<int,int>> conn;
  // counter of protrusion nodes
  int node = 0;
  //
  // iterate for all biological cells and for those that
  // contain at least one protrusion, then take that each
  // biological protrusion is a two-point segment, which is
  // described in Paraview as a VTK_LINE cell
  rm->ForEachAgent([&] (bdm::Agent* a) {
    if (auto* protrusion = dynamic_cast<bdm::CellProtrusion*>(a))
      if (nullptr!=protrusion->GetCell())
        {
          n_VTK_points += 2;
          n_VTK_cells += 1;
          //
          std::pair<int,int> nodes(node+0, node+1);
          conn.push_back(nodes);
          //
          node += 2;
        }
  });
  // sanity check
  ASSERT_(conn.size()==n_VTK_cells,
          "unexpected initialization error occurred");
  //
  bool set_a_dummy_protrusion = false;
  // in case there is no biological cell in the simulation
  // with protrusions, then simply create some "dummy" data
  // i.e., one segment from the one end to the opposite one
  // of the simulation domain, so as to avoid having the
  // Paraview file empty
  if ( ! n_VTK_points )
    { // set a dummy protrusion
      n_VTK_points += 2;
      n_VTK_cells += 1;
      //
      std::pair<int,int> nodes(0, 1);
      conn.push_back(nodes);
      //
      set_a_dummy_protrusion = true;
    }
  //
  // create the output VTU file
  std::ofstream fout(fname);
  ASSERT_(fout.good(),"file \""+fname+"\" cannot be accessed");
  //
  fout << "<?xml version=\"1.0\"?>" << std::endl;
  fout << "<VTKFile type=\"UnstructuredGrid\" version=\"0.1\" byte_order=\"LittleEndian\">" << std::endl;
  fout << "  <UnstructuredGrid>" << std::endl;
  fout << "    <Piece NumberOfPoints=\"" << n_VTK_points << "\" NumberOfCells=\"" << n_VTK_cells << "\">" << std::endl;
  fout << "      <Points>" << std::endl;
  fout << "        <DataArray type=\"Float64\" NumberOfComponents=\"3\" format=\"ascii\">" << std::endl;
  if ( set_a_dummy_protrusion )
    {
      const double a = params.get<double>("min_boundary"),
                   b = params.get<double>("max_boundary");
      fout << ' ' << FMT_(a) << ' ' << FMT_(a) << ' ' << FMT_(a);
      fout << ' ' << FMT_(b) << ' ' << FMT_(b) << ' ' << FMT_(b);
    }
  else
  rm->ForEachAgent([&] (bdm::Agent* a) {
    bdm::Double3 node;
    if (auto* protrusion = dynamic_cast<bdm::CellProtrusion*>(a))
      if (nullptr!=protrusion->GetCell())
        {
          const bdm::Double3 p = protrusion->GetPosition(),
                             n = protrusion->GetSpringAxis();
          node = p - n * 0.5;
          fout << ' ' << FMT_(node[0])
               << ' ' << FMT_(node[1])
               << ' ' << FMT_(node[2]);
          node = p + n * 0.5;
          fout << ' ' << FMT_(node[0])
               << ' ' << FMT_(node[1])
               << ' ' << FMT_(node[2]);
        }
  });
  fout << std::endl
       << "        </DataArray>" << std::endl;
  fout << "      </Points>" << std::endl;
  fout << "      <Cells>" << std::endl;
  fout << "        <DataArray type=\"Int32\" Name=\"offsets\" NumberOfComponents=\"1\" format=\"ascii\">" << std::endl;
  int offset = 0;
  for (int s=0; s<n_VTK_cells; s++)
    {
      // VTK_LINE
      offset += 2;
      fout << ' ' << offset;
    }
  fout << std::endl
       << "        </DataArray>" << std::endl;
  fout << "        <DataArray type=\"Int32\" Name=\"connectivity\" NumberOfComponents=\"1\" format=\"ascii\">" << std::endl;
  for (int s=0; s<n_VTK_cells; s++)
    {
      const std::pair<int,int>& line = conn[s];
      // VTK_LINE
      fout << ' ' << line.first
           << ' ' << line.second;
    }
  fout << std::endl
       << "        </DataArray>" << std::endl;
  fout << "        <DataArray type=\"Int32\" Name=\"types\" NumberOfComponents=\"1\" format=\"ascii\">" << std::endl;
  for (int s=0; s<n_VTK_cells; s++)
    {
      // VTK_LINE
      fout << ' ' << 3;
    }
  fout << std::endl
       << "        </DataArray>" << std::endl;
  fout << "      </Cells>" << std::endl;
  fout << "      <CellData>" << std::endl;
  fout << "        <DataArray type=\"Int32\" Name=\"age\" NumberOfComponents=\"1\" format=\"ascii\">" << std::endl;
  if ( set_a_dummy_protrusion )
    {
      fout << ' ' << 0;
    }
  else
    rm->ForEachAgent([&] (bdm::Agent* a) {
      if (auto* protrusion = dynamic_cast<bdm::CellProtrusion*>(a))
        if (nullptr!=protrusion->GetCell())
          {
            fout << ' ' << protrusion->GetAge();
          }
    });
  fout << std::endl
       << "        </DataArray>" << std::endl;
  fout << "        <DataArray type=\"Float64\" Name=\"radius\" NumberOfComponents=\"1\" format=\"ascii\">" << std::endl;
  if ( set_a_dummy_protrusion )
    {
      fout << ' ' << FMT_(0.0);
    }
  else
    rm->ForEachAgent([&] (bdm::Agent* a) {
      if (auto* protrusion = dynamic_cast<bdm::CellProtrusion*>(a))
        if (nullptr!=protrusion->GetCell())
          {
            fout << ' ' << FMT_(0.5*protrusion->GetDiameter());
          }
    });
  fout << std::endl
       << "        </DataArray>" << std::endl;
  fout << "        <DataArray type=\"Float64\" Name=\"length\" NumberOfComponents=\"1\" format=\"ascii\">" << std::endl;
  if ( set_a_dummy_protrusion )
    {
      fout << ' ' << FMT_(0.0);
    }
  else
    rm->ForEachAgent([&] (bdm::Agent* a) {
      if (auto* protrusion = dynamic_cast<bdm::CellProtrusion*>(a))
        if (nullptr!=protrusion->GetCell())
          {
            fout << ' ' << FMT_(protrusion->GetActualLength());
          }
    });
  fout << std::endl
       << "        </DataArray>" << std::endl;
  fout << "        <DataArray type=\"Float64\" Name=\"length2branch\" NumberOfComponents=\"1\" format=\"ascii\">" << std::endl;
  if ( set_a_dummy_protrusion )
    {
      fout << ' ' << FMT_(0.0);
    }
  else
    rm->ForEachAgent([&] (bdm::Agent* a) {
      if (auto* protrusion = dynamic_cast<bdm::CellProtrusion*>(a))
        if (nullptr!=protrusion->GetCell())
          {
            fout << ' ' << FMT_(protrusion->LengthToProximalBranchingPoint());
          }
    });
  fout << std::endl
       << "        </DataArray>" << std::endl;
  fout << "        <DataArray type=\"Int32\" Name=\"phenotype\" NumberOfComponents=\"1\" format=\"ascii\">" << std::endl;
  if ( set_a_dummy_protrusion )
    {
      fout << ' ' << 0;
    }
  else
    rm->ForEachAgent([&] (bdm::Agent* a) {
      if (auto* protrusion = dynamic_cast<bdm::CellProtrusion*>(a))
        if (nullptr!=protrusion->GetCell())
          {
            fout << ' ' << protrusion->GetCell()->GetPhenotype();
          }
    });
  fout << std::endl
       << "        </DataArray>" << std::endl;
  //++++++++++++++++++++++++
  if ( ! simplify_output ) {
  //++++++++++++++++++++++++
  fout << "        <DataArray type=\"Int32\" Name=\"can_sprout\" NumberOfComponents=\"1\" format=\"ascii\">" << std::endl;
  if ( set_a_dummy_protrusion )
    {
      fout << ' ' << 0;
    }
  else
    rm->ForEachAgent([&] (bdm::Agent* a) {
      if (auto* protrusion = dynamic_cast<bdm::CellProtrusion*>(a))
        if (nullptr!=protrusion->GetCell())
          {
            fout << ' ' << static_cast<int>(protrusion->GetCanSprout());
          }
    });
  fout << std::endl
       << "        </DataArray>" << std::endl;
  fout << "        <DataArray type=\"Int32\" Name=\"can_branch\" NumberOfComponents=\"1\" format=\"ascii\">" << std::endl;
  if ( set_a_dummy_protrusion )
    {
      fout << ' ' << 0;
    }
  else
    rm->ForEachAgent([&] (bdm::Agent* a) {
      if (auto* protrusion = dynamic_cast<bdm::CellProtrusion*>(a))
        if (nullptr!=protrusion->GetCell())
          {
            fout << ' ' << static_cast<int>(protrusion->GetCanBranch());
          }
    });
  fout << std::endl
       << "        </DataArray>" << std::endl;
  //++++++++++++++++++++++++
  } // ...end if-statement
  //++++++++++++++++++++++++
  fout << "      </CellData>" << std::endl;
  fout << "    </Piece>" << std::endl;
  fout << "  </UnstructuredGrid>" << std::endl;
  fout << "</VTKFile>" << std::endl;
  // ...end of VTU file
}
// =============================================================================
inline
void save_diffusion_grid_data(bdm::Simulation& sim, const int time)
{
  // access BioDynaMo's resource manager
  auto* rm = sim.GetResourceManager();
  //
  const std::string fname = params.get<std::string>("output_directory")
                          + "/" + params.get<std::string>("simulation_title")
                          + "/diffusion_grid." + std::to_string(time) + ".vtu";
  //
  const bool simplify_output = params.get<bool>("simplify_output");
  //
  const std::vector<std::string>& substances =
    params.get<std::vector<std::string>>("substances");
  //
  const int N = params.get<int>("diffusion_grid/spatial_resolution");
  const double S_min = params.get<double>("min_boundary"),
               S_max = params.get<double>("max_boundary"),
               DS = (S_max-S_min) / N;
  //
  // space vectors corresponding to the diffusion grid
  // the size of which in principle is the same for all substances
  if (dg_vec.empty())
    {
      // check first for type of simulation domain
      if (params.get<bool>("simulation_domain_is_2D"))
        {
          // iterate for all points of the Cartesian grid
          for (int K=N/2-1; K<=N/2+1; K++)
            {
              const double Z = S_min + DS * K;
              for (int J=1; J<N; J++)
                {
                  const double Y = S_min + DS * J;
                  for (int I=1; I<N; I++)
                    {
                      const double X = S_min + DS * I;
                      // upload this point into container
                      dg_vec.push_back( {X, Y, Z} );
                    }
                }
            }
        }
      else
        {
          // iterate for all points of the Cartesian grid
          for (int K=1; K<N; K++)
            {
              const double Z = S_min + DS * K;
              for (int J=1; J<N; J++)
                {
                  const double Y = S_min + DS * J;
                  for (int I=1; I<N; I++)
                    {
                      const double X = S_min + DS * I;
                      // upload this point into container
                      dg_vec.push_back( {X, Y, Z} );
                    }
                }
            }
        }
      // ...initialization is complete
    }
  // for the diffusion grid (which works for all biochemicals in that
  // respect) we save the sample points of BioDynaMo's in-house
  // finite difference solver as a point cloud, which is represented
  // in Paraview as a VTK_POLY_VERTEX cell
  //
  const int n_points = dg_vec.size();
  //
  // create the output VTU file
  std::ofstream fout(fname);
  ASSERT_(fout.good(),"file \""+fname+"\" cannot be accessed");
  //
  fout << "<?xml version=\"1.0\"?>" << std::endl;
  fout << "<VTKFile type=\"UnstructuredGrid\" version=\"0.1\" byte_order=\"LittleEndian\">" << std::endl;
  fout << "  <UnstructuredGrid>" << std::endl;
  fout << "    <Piece NumberOfPoints=\"" << n_points << "\" NumberOfCells=\"1\">" << std::endl;
  fout << "      <Points>" << std::endl;
  fout << "        <DataArray type=\"Float64\" NumberOfComponents=\"3\" format=\"ascii\">" << std::endl;
  for (int P=0; P<n_points; P++)
    {
      const bdm::Double3& vec = dg_vec[P];
      fout << ' ' << FMT_(vec[0])
           << ' ' << FMT_(vec[1])
           << ' ' << FMT_(vec[2]);
    }
  fout << std::endl
       << "        </DataArray>" << std::endl;
  fout << "      </Points>" << std::endl;
  fout << "      <PointData>" << std::endl;
  for ( std::vector<std::string>::const_iterator
        ci=substances.begin(); ci!=substances.end(); ci++ )
    {
      // access the BioDynaMo diffusion grid
      auto* dg = rm->GetDiffusionGrid(*ci);
      // label of the diffusion grid component
      auto label = dg->GetContinuumName();
      //
      fout << "        <DataArray type=\"Float64\" Name=\""+label+"\" NumberOfComponents=\"1\" format=\"ascii\">" << std::endl;
      for (int P=0; P<n_points; P++)
        {
          const double& biochem = dg->GetValue(dg_vec[P]);
          if (biochem>1e-20)
            fout << ' ' << FMT_(biochem);
          else
            fout << ' ' << FMT_(0.0);
        }
      fout << std::endl
           << "        </DataArray>" << std::endl;
      //++++++++++++++++++++++++
      if ( ! simplify_output ) {
      //++++++++++++++++++++++++
      fout << "        <DataArray type=\"Float64\" Name=\"Grad_"+label+"\" NumberOfComponents=\"3\" format=\"ascii\">" << std::endl;
      for (int P=0; P<n_points; P++)
        {
          bdm::Double3 biochem_grad;
          dg->GetGradient(dg_vec[P], &biochem_grad);
          if (L2norm(biochem_grad)>1e-20)
            fout << ' ' << FMT_(biochem_grad[0])
                 << ' ' << FMT_(biochem_grad[1])
                 << ' ' << FMT_(biochem_grad[2]);
          else
            fout << ' ' << FMT_(0.0)
                 << ' ' << FMT_(0.0)
                 << ' ' << FMT_(0.0);
        }
      fout << std::endl
           << "        </DataArray>" << std::endl;
      //++++++++++++++++++++++++
      } // ...end if-statement
      //++++++++++++++++++++++++
      //...end loop for this substance
    }
  if ( params.have_parameter<std::string>("convection/dynamic/from_file") )
  {
    const int SpaceDimension = params.get<bool>("simulation_domain_is_2D") ? 2 : 3;
    //
    fout << "        <DataArray type=\"Float64\" Name=\"convection\" NumberOfComponents=\"3\" format=\"ascii\">" << std::endl;
    if (2==SpaceDimension)
      {
        for (int P=0; P<n_points; P++)
          {
            for (int ispdm=0; ispdm<SpaceDimension; ispdm++)
              {
                const std::string name = "convection_" + std::to_string(ispdm);
                // access the BioDynaMo diffusion grid
                auto* dg = rm->GetDiffusionGrid(name);
                // print out the convection component
                fout << ' ' << FMT_(dg->GetValue(dg_vec[P]));
              }
            {
              // print out the convection component
              fout << ' ' << FMT_(0.0);
            }
          }
      }
    else
      {
        for (int P=0; P<n_points; P++)
          {
            for (int ispdm=0; ispdm<SpaceDimension; ispdm++)
              {
                const std::string name = "convection_" + std::to_string(ispdm);
                // access the BioDynaMo diffusion grid
                auto* dg = rm->GetDiffusionGrid(name);
                // print out the convection component
                fout << ' ' << FMT_(dg->GetValue(dg_vec[P]));
              }
          }
      }
    fout << std::endl
         << "        </DataArray>" << std::endl;
  }
  fout << "      </PointData>" << std::endl;
  fout << "      <Cells>" << std::endl;
  fout << "        <DataArray type=\"Int32\" Name=\"offsets\" NumberOfComponents=\"1\" format=\"ascii\">" << std::endl;
  int offset = 0;
  // VTK_POLY_VERTEX
  offset += n_points;
  fout << ' ' << offset;
  fout << std::endl
       << "        </DataArray>" << std::endl;
  fout << "        <DataArray type=\"Int32\" Name=\"connectivity\" NumberOfComponents=\"1\" format=\"ascii\">" << std::endl;
  for (int P=0; P<n_points; P++) {
    // VTK_POLY_VERTEX
    fout << ' ' << P;
  }
  fout << std::endl
       << "        </DataArray>" << std::endl;
  fout << "        <DataArray type=\"Int32\" Name=\"types\" NumberOfComponents=\"1\" format=\"ascii\">" << std::endl;
  // VTK_POLY_VERTEX
  fout << ' ' << 2;
  fout << std::endl
       << "        </DataArray>" << std::endl;
  fout << "      </Cells>" << std::endl;
  fout << "    </Piece>" << std::endl;
  fout << "  </UnstructuredGrid>" << std::endl;
  fout << "</VTKFile>" << std::endl;
  // ...end of VTU file
}
// =============================================================================
inline
void save_vessel_data(bdm::Simulation& sim, const int time)
{
  // access BioDynaMo's resource manager
  auto* rm = sim.GetResourceManager();
  //
  const std::string fname = params.get<std::string>("output_directory")
                          + "/" + params.get<std::string>("simulation_title")
                          + "/vessels." + std::to_string(time) + ".vtu";
  //
  if (!params.get<bool>("simulation_models_vessels"))
    return;
  //
  const bool simplify_output = params.get<bool>("simplify_output");
  //
  unsigned int n_VTK_points = 0;
  unsigned int n_VTK_cells = 0;
  //
  // connectivity for all vessels (line segments)
  std::vector<std::pair<int,int>> conn;
  // counter of vascular nodes
  int node = 0;
  //
  // we iterate for all vessel agents and we consider being
  // exported as two-point line segments - these are represented
  // in Paraview as VTK_LINE cells
  rm->ForEachAgent([&] (bdm::Agent* a) {
    if (auto* vessel = dynamic_cast<bdm::Vessel*>(a))
      {
        n_VTK_points += 2;
        n_VTK_cells += 1;
        //
        std::pair<int,int> nodes(node+0, node+1);
        conn.push_back(nodes);
        //
        node += 2;
      }
  });
  // sanity check
  ASSERT_(conn.size()==n_VTK_cells,
          "unexpected initialiazation error occurred");
  //
  // create the output VTU file
  std::ofstream fout(fname);
  ASSERT_(fout.good(),"file \""+fname+"\" cannot be accessed");
  //
  fout << "<?xml version=\"1.0\"?>" << std::endl;
  fout << "<VTKFile type=\"UnstructuredGrid\" version=\"0.1\" byte_order=\"LittleEndian\">" << std::endl;
  fout << "  <UnstructuredGrid>" << std::endl;
  fout << "    <Piece NumberOfPoints=\"" << n_VTK_points << "\" NumberOfCells=\"" << n_VTK_cells << "\">" << std::endl;
  fout << "      <Points>" << std::endl;
  fout << "        <DataArray type=\"Float64\" NumberOfComponents=\"3\" format=\"ascii\">" << std::endl;
  rm->ForEachAgent([&] (bdm::Agent* a) {
    bdm::Double3 node;
    if (auto* vessel = dynamic_cast<bdm::Vessel*>(a))
      {
        const bdm::Double3 p = vessel->GetPosition(),
                           n = vessel->GetSpringAxis();
        node = p - n * 0.5;
        fout << ' ' << FMT_(node[0])
             << ' ' << FMT_(node[1])
             << ' ' << FMT_(node[2]);
        node = p + n * 0.5;
        fout << ' ' << FMT_(node[0])
             << ' ' << FMT_(node[1])
             << ' ' << FMT_(node[2]);
      }
  });
  fout << std::endl
       << "        </DataArray>" << std::endl;
  fout << "      </Points>" << std::endl;
  fout << "      <Cells>" << std::endl;
  fout << "        <DataArray type=\"Int32\" Name=\"offsets\" NumberOfComponents=\"1\" format=\"ascii\">" << std::endl;
  int offset = 0;
  for (int s=0; s<n_VTK_cells; s++)
    {
      // VTK_LINE
      offset += 2;
      fout << ' ' << offset;
    }
  fout << std::endl
       << "        </DataArray>" << std::endl;
  fout << "        <DataArray type=\"Int32\" Name=\"connectivity\" NumberOfComponents=\"1\" format=\"ascii\">" << std::endl;
  for (int s=0; s<n_VTK_cells; s++)
    {
      const std::pair<int,int>& line = conn[s];
      // VTK_LINE
      fout << ' ' << line.first
           << ' ' << line.second;
    }
  fout << std::endl
       << "        </DataArray>" << std::endl;
  fout << "        <DataArray type=\"Int32\" Name=\"types\" NumberOfComponents=\"1\" format=\"ascii\">" << std::endl;
  for (int s=0; s<n_VTK_cells; s++)
    {
      // VTK_LINE
      fout << ' ' << 3;
    }
  fout << std::endl
       << "        </DataArray>" << std::endl;
  fout << "      </Cells>" << std::endl;
  fout << "      <CellData>" << std::endl;
  fout << "        <DataArray type=\"Int32\" Name=\"age\" NumberOfComponents=\"1\" format=\"ascii\">" << std::endl;
  rm->ForEachAgent([&] (bdm::Agent* a) {
    if (auto* vessel = dynamic_cast<bdm::Vessel*>(a))
      {
        fout << ' ' << vessel->GetAge();
      }
  });
  fout << std::endl
       << "        </DataArray>" << std::endl;
  fout << "        <DataArray type=\"Float64\" Name=\"radius\" NumberOfComponents=\"1\" format=\"ascii\">" << std::endl;
  rm->ForEachAgent([&] (bdm::Agent* a) {
    if (auto* vessel = dynamic_cast<bdm::Vessel*>(a))
      {
        fout << ' ' << FMT_(0.5*vessel->GetDiameter());
      }
  });
  fout << std::endl
       << "        </DataArray>" << std::endl;
  fout << "        <DataArray type=\"Float64\" Name=\"length\" NumberOfComponents=\"1\" format=\"ascii\">" << std::endl;
  rm->ForEachAgent([&] (bdm::Agent* a) {
    if (auto* vessel = dynamic_cast<bdm::Vessel*>(a))
      {
        fout << ' ' << FMT_(vessel->GetActualLength());
      }
  });
  fout << std::endl
       << "        </DataArray>" << std::endl;
  fout << "        <DataArray type=\"Float64\" Name=\"length2branch\" NumberOfComponents=\"1\" format=\"ascii\">" << std::endl;
  rm->ForEachAgent([&] (bdm::Agent* a) {
    if (auto* vessel = dynamic_cast<bdm::Vessel*>(a))
      {
        fout << ' ' << FMT_(vessel->LengthToProximalBranchingPoint());
      }
  });
  fout << std::endl
       << "        </DataArray>" << std::endl;
  fout << "        <DataArray type=\"Float64\" Name=\"volume\" NumberOfComponents=\"1\" format=\"ascii\">" << std::endl;
  rm->ForEachAgent([&] (bdm::Agent* a) {
    if (auto* vessel = dynamic_cast<bdm::Vessel*>(a))
      {
        fout << ' ' << FMT_(vessel->GetVolume());
      }
  });
  fout << std::endl
       << "        </DataArray>" << std::endl;
  fout << "        <DataArray type=\"Int32\" Name=\"vessel_ID\" NumberOfComponents=\"1\" format=\"ascii\">" << std::endl;
  rm->ForEachAgent([&] (bdm::Agent* a) {
    if (auto* vessel = dynamic_cast<bdm::Vessel*>(a))
      {
        fout << ' ' << vessel->GetVesselID();
      }
  });
  fout << std::endl
       << "        </DataArray>" << std::endl;
  //++++++++++++++++++++++++
  if ( ! simplify_output ) {
  //++++++++++++++++++++++++
  fout << "        <DataArray type=\"Int32\" Name=\"can_grow\" NumberOfComponents=\"1\" format=\"ascii\">" << std::endl;
  rm->ForEachAgent([&] (bdm::Agent* a) {
    if (auto* vessel = dynamic_cast<bdm::Vessel*>(a))
      {
        fout << ' ' << static_cast<int>(vessel->GetCanGrow());
      }
  });
  fout << std::endl
       << "        </DataArray>" << std::endl;
  fout << "        <DataArray type=\"Int32\" Name=\"can_branch\" NumberOfComponents=\"1\" format=\"ascii\">" << std::endl;
  rm->ForEachAgent([&] (bdm::Agent* a) {
    if (auto* vessel = dynamic_cast<bdm::Vessel*>(a))
      {
        fout << ' ' << static_cast<int>(vessel->GetCanBranch());
      }
  });
  fout << std::endl
       << "        </DataArray>" << std::endl;
  fout << "        <DataArray type=\"Int32\" Name=\"can_sprout\" NumberOfComponents=\"1\" format=\"ascii\">" << std::endl;
  rm->ForEachAgent([&] (bdm::Agent* a) {
    if (auto* vessel = dynamic_cast<bdm::Vessel*>(a))
      {
        fout << ' ' << static_cast<int>(vessel->GetCanSprout());
      }
  });
  fout << std::endl
       << "        </DataArray>" << std::endl;
  fout << "        <DataArray type=\"Int32\" Name=\"is_terminal\" NumberOfComponents=\"1\" format=\"ascii\">" << std::endl;
  rm->ForEachAgent([&] (bdm::Agent* a) {
    if (auto* vessel = dynamic_cast<bdm::Vessel*>(a))
      {
        fout << ' ' << static_cast<int>(vessel->IsTerminal());
      }
  });
  fout << std::endl
       << "        </DataArray>" << std::endl;
  //++++++++++++++++++++++++
  } // ...end if-statement
  //++++++++++++++++++++++++
  fout << "      </CellData>" << std::endl;
  fout << "    </Piece>" << std::endl;
  fout << "  </UnstructuredGrid>" << std::endl;
  fout << "</VTKFile>" << std::endl;
  // ...end of VTU file
}
// =============================================================================
#endif // _export2Paraview_H_
// =============================================================================
