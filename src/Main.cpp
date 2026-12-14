/*
 <Mix-mesher: region type. This program generates a mixed-elements 2D mesh>

 Copyright (C) <2013,2020>  <Claudio Lobos> All rights reserved.

 This program is free software: you can redistribute it and/or modify
 it under the terms of the GNU Lesser General Public License as published by
 the Free Software Foundation, either version 3 of the License, or
 (at your option) any later version.

 This program is distributed in the hope that it will be useful,
 but WITHOUT ANY WARRANTY; without even the implied warranty of
 MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 GNU Lesser General Public License for more details.

 You should have received a copy of the GNU General Public License
 along with this program.  If not, see <http://www.gnu.org/licenses/lgpl.txt>
 */
/**
* @file Main.cpp
* @author Claudio Lobos, Fabrice Jaillet
* @version 0.1
* @brief
**/

#include "EdgeInfo.h"
#include "Mesher.h"
#include "Polyline.h"
#include "FEMesh.h"
#include "Services.h"
#include "RefinementCubeRegion.h"
#include "RefinementSurfaceRegion.h"
#include "RefinementFunctionRegion.h"
#include "RefinementDrawingRegion.h"
#include "RefinementInputSurfaceRegion.h"
#include "RefinementBoundaryRegion.h"
#include "RefinementAllRegion.h"
#include "Point3D.h"
#include "RunStats.h"
#include <string>
#include <cctype>
#include <ctime>
#include <time.h>
#include <chrono>
#include <limits>

using std::atoi;
using std::cout;
using std::cerr;
using std::vector;
using std::string;
using std::endl;
using Clobscode::RefinementRegion;
using Clobscode::RefinementCubeRegion;
using Clobscode::RefinementSurfaceRegion;
using Clobscode::RefinementBoundaryRegion;
using Clobscode::RefinementAllRegion;
using Clobscode::RefinementInputSurfaceRegion;
using Clobscode::RefinementFunctionRegion;
using Clobscode::RefinementDrawingRegion;
using Clobscode::Point3D;
using Clobscode::Services;
using Clobscode::EdgeInfo;

namespace chrono = std::chrono;

//-------------------------------------------------------------------
//-------------------------------------------------------------------

void endMsg(){
    cout << std::flush;
    cerr << "use: ./mesher [-p] input.poly [-u] output\n";
    cerr << "              [-s] ref_level [-a] ref_level [-b] file.reg\n";
    cerr << "              [-r] input_surface rl [-g] [-v] [-e]\n";
    cerr << "where:\n";
    cerr << "  one of the parameters must be an input surface mesh in\n";
    cerr << "  mdl or poly format. If output name is not provided it\n";
    cerr << "  will be saved in input_name.???. Options:\n";
    cerr << "    -d input surface as .mdl file (alternative to -p).\n";
    cerr << "    -s Refine Quadrants intersecting the input surface.\n";
    cerr << "       Parameter ref_level is the refinement level\n";
    cerr << "    -a Refine all elements in the input domain.\n";
    cerr << "       Parameter ref_level is the refinement level\n";
    cerr << "    -b Refine block regions provided in file file.reg\n";
    cerr << "    -r Refine surface region. Will refine all the elements\n";
    cerr << "       in the provided input_surface at level rl\n";
    cerr << "    -f Refine Quadrants that interects a function at level rl\n";
    cerr << "    -w Refine Quadrants that interects a Drawing a level rl\n";
    cerr << "       Segments (not necessarily connected) are given in a Polyline file.\n";
    cerr << "    -e Debugging mode\n";
    cerr << "    -q if supported (only VTK by now), write quality attributes to output file.\n";
    cerr << "    -t just for testing... Do not use!\n";
    cerr << "    -g save output mesh in GetFem format (gmf) \n";
    cerr << "    -v save output mesh + input in VTK ASCII format (vtk)\n";
    cerr << "    -m save output mesh in M3D ASCII format (m3d)\n";
    cerr << "    -x save output mesh in GMSH ASCII format (gmsh)\n";
    cerr << "    -i save output mesh in MVM ASCII format (mvm)\n";
    cerr << "    -o save output mesh in OFF ASCII format (off)\n";
    cerr << "    -n Sample grid size for winding numbers (e.g., -n 2 for 2x2 grid)\n";
    cerr << "    -T Enable TUSQH subdivision: refine a cell only while its sample-\n";
    cerr << "       point winding numbers are ambiguous (some inside, some outside).\n";
    cerr << "       Combines with -a / -r / etc. to cap the maximum depth.\n";
    cerr << "    -N Sample grid size used by the TUSQH subdivision criterion\n";
    cerr << "       (defaults to 2). Independent of -n (which is for VF output).\n";
    cerr << "    -E Also refine cells that geometrically intersect an input edge\n";
    cerr << "       (legacy behaviour layered on top of TUSQH).\n";
    cerr << "    -M Extra TUSQH resolve depth: number of additional pure-TUSQH\n";
    cerr << "       iterations applied to the Mixed leaves left at qrl=maxDepth\n";
    cerr << "       by the main subdivision loop. Default 0 (no resolve pass).\n";
    cerr << "       Only meaningful with -T.\n";
    cerr << "    -J Enable TUSQH sub-cell volume fractions (vertices + edges)\n";
    cerr << "       and archipelago resolution (paper §3.3+§3.4). The\n";
    cerr << "       component-merge step currently only removes components\n";
    cerr << "       with fewer than -L quads; the joining step is logged.\n";
    cerr << "    -K Sample grid size used by the sub-cell subgrid sampling\n";
    cerr << "       (defaults to 2). Only meaningful with -J.\n";
    cerr << "    -F TUSQH sub-cell join threshold (0..1, default 0.5).\n";
    cerr << "       Vertices / edges with sub-cell VF >= -F are considered\n";
    cerr << "       interior and may be used as bridges between components.\n";
    cerr << "    -L Minimum number of leaf quads for a connected component\n";
    cerr << "       to survive the archipelago resolver (default 5).\n";
    cerr << "    -P mode  Pinch resolution (paper TUSQH 3.4), with -J:\n";
    cerr << "           0 = off (default),\n";
    cerr << "           1/2 = on: two diagonal cells of the same size meeting only\n";
    cerr << "           at a vertex are separated (vertex sub-cell VF < -F) or\n";
    cerr << "           connected (>= -F) with the one-to-five split. Pinches\n";
    cerr << "           next to finer cells are skipped (and reported).\n";
    cerr << "           3 = sub-cell rule of Theorem 4.1: also separate face\n";
    cerr << "           neighbours whose shared edge has sub-cell VF < -F\n";
    cerr << "           (cells split 3x3; same-size neighbourhoods only).\n";
    // ----- Modificado por Joaquin Fierro --------------
    cerr << "    -V t Tusqh volume-fraction threshold in [0,1]: keep the cells\n";
    cerr << "       whose volume fraction (average of generalized winding\n";
    cerr << "       numbers of their samples) is >= t. Also the default for\n";
    cerr << "       -F, and sets -n 4 unless -n is given. Use with -T.\n";
    cerr << "    -U Uniform background grid: with -T, split every cell down to\n";
    cerr << "       the maximum level (the paper's fixed grid). Also writes\n";
    cerr << "       NAME_vf.txt with every cell's volume fraction.\n";
    cerr << "    -G n Background grid with n square cells across the shorter\n";
    cerr << "       side of the input bounding box (default: 1 cell, then\n";
    cerr << "       2^a after -a levels). With -U -a 0 this gives any grid size.\n";
    cerr << "    -C With -T -V (adaptive, no -U/-J): after thresholding, merge\n";
    cerr << "       every 4 kept sibling cells into their parent while the\n";
    cerr << "       quadtree stays one-irregular. The region is unchanged.\n";
    cerr << "    -h activate persistent homology proyect\n";
    // ------- Fin modificacion --------
}

//-------------------------------------------------------------------
//-------------------------------------------------------------------

// Compute metrics that are derivable from the FEMesh alone (no need to
// re-iterate Quadrants).  These are appended to the stats already
// collected by Mesher during the pipeline.
static Clobscode::RunStats computeDerivedStats(
    const std::shared_ptr<Clobscode::FEMesh> &output,
    const Clobscode::Mesher &mesher,
    double gen_ms, double write_ms, double all_ms)
{
    using namespace Clobscode;
    RunStats stats = mesher.getStats();
    stats.gen_time_ms   = gen_ms;
    stats.write_time_ms = write_ms;
    stats.all_time_ms   = all_ms;

    if (!output) {
        return stats;
    }

    const auto &elements = output->getElements();
    stats.n_elements_total = (unsigned int)elements.size();
    for (const auto &e : elements) {
        if (e.size() == 3) stats.n_triangles++;
        else if (e.size() == 4) stats.n_quads++;
    }
    stats.quad_triangle_ratio = stats.n_quads > 0
        ? (double)stats.n_triangles / (double)stats.n_quads
        : (stats.n_triangles > 0 ? std::numeric_limits<double>::infinity() : 0.0);

    stats.n_points        = (unsigned int)output->getPoints().size();
    stats.n_outside_nodes = (unsigned int)output->getOutsideNodes().size();

    // Quality metrics (only populated when decoration is on).
    const auto &minAngles = output->getMinAngles();
    const auto &maxAngles = output->getMaxAngles();
    if (!minAngles.empty()) {
        double minA =  std::numeric_limits<double>::infinity();
        double maxA = -std::numeric_limits<double>::infinity();
        double minATri =  std::numeric_limits<double>::infinity();
        double maxATri = -std::numeric_limits<double>::infinity();
        double minAQuad =  std::numeric_limits<double>::infinity();
        double maxAQuad = -std::numeric_limits<double>::infinity();
        for (size_t i = 0; i < minAngles.size(); ++i) {
            const double a = minAngles[i];
            minA  = std::min(minA,  a);
            maxA  = std::max(maxA,  maxAngles[i]);
            if (i < elements.size() && elements[i].size() == 3) {
                minATri = std::min(minATri, a);
                maxATri = std::max(maxATri, maxAngles[i]);
            } else if (i < elements.size() && elements[i].size() == 4) {
                minAQuad = std::min(minAQuad, a);
                maxAQuad = std::max(maxAQuad, maxAngles[i]);
            }
        }
        if (std::isfinite(minATri))  stats.min_angle_tri  = minATri;
        if (std::isfinite(maxATri))  stats.max_angle_tri  = maxATri;
        if (std::isfinite(minAQuad)) stats.min_angle_quad = minAQuad;
        if (std::isfinite(maxAQuad)) stats.max_angle_quad = maxAQuad;
    }

    // Refinement level distribution.
    const auto &refLevels = output->getRefLevels();
    if (!refLevels.empty()) {
        unsigned int mn = std::numeric_limits<unsigned int>::max();
        unsigned int mx = 0;
        unsigned long long sum = 0;
        for (auto lvl : refLevels) {
            mn = std::min(mn, (unsigned int)lvl);
            mx = std::max(mx, (unsigned int)lvl);
            sum += lvl;
            if (lvl < RunStats::MAX_LEVEL_SLOTS) {
                stats.n_elements_at_level[lvl]++;
            }
        }
        stats.min_ref_level  = mn;
        stats.max_ref_level  = mx;
        stats.mean_ref_level = (double)sum / (double)refLevels.size();
    }

    return stats;
}

//-------------------------------------------------------------------
//-------------------------------------------------------------------

int main(int argc,char** argv){
	
    if (argc<4) {
        endMsg();
        return EXIT_FAILURE;
    }
    
	//const int n_meshes = 1;
    string in_name, out_name;
	bool out_name_given = false, in_name_given = false;
//	bool edge_projection = false;
	
	unsigned short ref_level = 0, rl = 0, cminrl=0, omaxrl=0;
    //cminrl: current min refinement level (used when starting from an Quadtree mesh)
    //omaxrl: old max refinement level (used when starting from an Quadtree mesh)
    list<unsigned int> roctli;
    //this list contains the index of the Quadrants previously generated that need
    //one extra level of refinement.
    
	list<RefinementRegion *> all_regions;
    RefinementRegion *rr;

    vector<double> bounds;
    Point3D pmin,pmax;
    
    vector<Clobscode::Polyline> inputs;
//    inputs.reserve(4);
    //Clobscode::Services io;
    
    bool getfem=false, gmshformat=false, vtkformat=false, Quadrant_start=false, m3dfor=false;
    bool mvmfor=false, offfor=false;
    bool decoration=false; //if supported, write quality attributes to output file
    bool region_ref = false;//to write region refinement in vtk format
    bool debugging = false;
    unsigned int mSampleSize = 1; // 2
    bool useTusqh = false;
    unsigned int tusqhSampleSize = 2;
    bool refineOnEdgeIntersect = false;
    unsigned int tusqhExtraResolveDepth = 0;
    bool useSubgrid = false;
    unsigned int subgridSampleSize = 2;
    double subgridJoinThreshold = 0.5;
    unsigned int subgridMinComponentCells = 5;
    // Pinch detection mode (paper TUSQH §3.4). 0 = off, 1 = regular
    // 2x2 vertices only, 2 = include hanging-node cases.
    unsigned int pinchDetectionMode = 0;
    // Tusqh volume-fraction threshold (-V); negative means not given.
    double vfThreshold = -1.0;
    bool uniformGrid = false;
    unsigned int rootCells = 0;
    bool coarsen = false;
    bool joinThresholdGiven = false;
    bool sampleSizeGiven = false;
    // ----- Modificado por Joaquin Fierro --------------
    bool Aliasing = false;
    // ----- Fin modificacion
    
    //for reading an Quadrant mesh as starting point.
    vector<MeshPoint> oct_points;
    vector<Quadrant> oct_Quadrants;
    map<QuadEdge, EdgeInfo> oct_edges;
    vector<unsigned int> oct_ele_link;
    GeometricTransform gt;
    
    for (int i=1; i<argc; i++) {
        
		if (argv[i][0]!='-') {
			cout << "Error: expected option -X and got " << argv[i] << "\n";
			endMsg();
            return EXIT_FAILURE;
		}
        
        bool inout = false;
        switch (argv[i][1]) {
            case 'g':
            // ----- Modificado por Joaquin Fierro --------------
            case 'h':
            // ----- Fin modificacion
            case 'v':
            case 'm':
            case 'x':
            case 'i':
            case 'o':
            case 'q':
            case 'w':
            case 'e':
            case 'T':
            case 'E':
            case 'J':
            case 'U':
            case 'C':
                inout = true;
                break;
            default:
                break;
        }
        
        if (argc==i+1 && !inout) {
            std::cerr << "Error: expected argument for option " << argv[i] << "\n" << std::flush;
			endMsg();
            exit (EXIT_FAILURE);
		}
        switch (argv[i][1]) {
            case 'T':
                useTusqh = true;
                break;
            case 'N':
                tusqhSampleSize = atoi(argv[i+1]);
                if (tusqhSampleSize < 1) {
                    std::cerr << "Warning: -N requires s>=1, got "
                              << tusqhSampleSize << " -> using 2\n";
                    tusqhSampleSize = 2;
                }
                i++;
                break;
            case 'E':
                refineOnEdgeIntersect = true;
                break;
            case 'M':
                tusqhExtraResolveDepth = atoi(argv[i+1]);
                if (tusqhExtraResolveDepth > 16) {
                    cerr << "Warning: -M " << tusqhExtraResolveDepth
                         << " is very large, capping to 16\n";
                    tusqhExtraResolveDepth = 16;
                }
                i++;
                break;
            case 'J':
                useSubgrid = true;
                break;
            case 'K':
                subgridSampleSize = atoi(argv[i+1]);
                if (subgridSampleSize < 2) {
                    cerr << "Warning: -K requires s>=2, got "
                         << subgridSampleSize << " -> using 2\n";
                    subgridSampleSize = 2;
                }
                i++;
                break;
            case 'F':
                subgridJoinThreshold = std::atof(argv[i+1]);
                joinThresholdGiven = true;
                if (subgridJoinThreshold < 0.0 || subgridJoinThreshold > 1.0) {
                    cerr << "Warning: -F threshold " << subgridJoinThreshold
                         << " outside [0,1]; clamping\n";
                    subgridJoinThreshold = std::max(0.0, std::min(1.0, subgridJoinThreshold));
                }
                i++;
                break;
            case 'L':
                subgridMinComponentCells = (unsigned int)atoi(argv[i+1]);
                if (subgridMinComponentCells == 0) {
                    cerr << "Warning: -L must be >= 1; setting to 1\n";
                    subgridMinComponentCells = 1;
                }
                i++;
                break;
            case 'P':
                pinchDetectionMode = (unsigned int)atoi(argv[i+1]);
                if (pinchDetectionMode > 3) {
                    cerr << "Warning: -P mode " << pinchDetectionMode
                         << " not supported; clamping to 3\n";
                    pinchDetectionMode = 3;
                }
                i++;
                break;
            case 'V':
                vfThreshold = std::atof(argv[i+1]);
                if (vfThreshold < 0.0 || vfThreshold > 1.0) {
                    cerr << "Warning: -V threshold " << vfThreshold
                         << " outside [0,1]; clamping\n";
                    vfThreshold = std::max(0.0, std::min(1.0, vfThreshold));
                }
                i++;
                break;
            case 'U':
                uniformGrid = true;
                break;
            case 'C':
                coarsen = true;
                break;
            case 'G':
                rootCells = (unsigned int)std::max(0, atoi(argv[i+1]));
                i++;
                break;
            case 't': //test polyline
                for (uint i=0;i<inputs.size();++i) {
                    std::cerr << inputs[i].crossingNumber(Point3D(.5,0.5,0.0));
                    std::cerr << inputs[i].crossingNumber(Point3D(1.0,0.0,0.0));
                    std::cerr << inputs[i].crossingNumber(Point3D(0.42,0.49,0.0));
                    std::cerr << inputs[i].crossingNumber(Point3D(1.0000000001,0.0,0.0));
                    std::cerr << inputs[i].crossingNumber(Point3D(.99999999999,0.0,0.0)) << std::endl;
                    std::cerr << inputs[i].windingNumber(Point3D(0.5,0.5,1.0));
                    std::cerr << inputs[i].windingNumber(Point3D(0.2,1.2,1.0));
                    std::cerr << inputs[i].windingNumber(Point3D(1.2,0.2,1.0));
                    std::cerr << inputs[i].windingNumber(Point3D(0.4,0.3,1.0));
                    std::cerr << inputs[i].windingNumber(Point3D(.9999999999999999,1.0,0.0));
                    std::cerr << inputs[i].windingNumber(Point3D(1.0000000001,0.000000001,0.0));
                    std::cerr << inputs[i].windingNumber(Point3D(0.9999999999,0.999999999,0.0)) << std::endl;
                    std::cerr << inputs[i].getProjection(Point3D(0.5,0.50000001,0.0))<< std::endl;
                    std::cerr << inputs[i].getProjection(Point3D(0.2,1.2,0.0))<< std::endl;
                    std::cerr << inputs[i].getProjection(Point3D(1.2,0.2,0.0))<< std::endl;
                    std::cerr << inputs[i].getProjection(Point3D(1.2,0.2,1.0))<< std::endl;
                    std::cerr << inputs[i].getProjection(Point3D(.9999999999999999,1.0,0.0))<< std::endl;
                    std::cerr << inputs[i].getProjection(Point3D(1.0000000001,0.000000001,0.0))<< std::endl;
                    std::cerr << inputs[i].getProjection(Point3D(0.9999999999,0.999999999,0.0)) << std::endl;
                    std::cerr << inputs[i].getCentroid() << std::endl;
                }
                break;
            case 'd':
                in_name = argv[i+1];

                if (!Services::ReadMdlMesh(in_name,inputs)) {
                    std::cerr << "couldn't read file " << argv[i+1] << std::endl;
                    return EXIT_FAILURE;
                }
                in_name_given = true;
                i++;
                break;
            case 'p': //read a .poly file (Triangle)
                in_name = argv[i+1];

                if (!Services::ReadPolyFile(in_name,inputs)) {
                    std::cerr << "couldn't read file " << argv[i+1] << std::endl;
                    return EXIT_FAILURE;
                }
                in_name_given = true;
                i++;
                break;
            case 'u':
                out_name = argv[i+1];
                out_name_given = true;
                i++;
                break;
            case 'g':
                getfem = true;
                break;
            case 'x':
                gmshformat = true;
                break;
            case 'v':
                vtkformat = true;
                break;
            case 'q':
                decoration = true;
                break;
            case 'm':
                m3dfor = true;
                break;
            case 'i':
                mvmfor = true;
                break;
            case 'o':
                offfor = true;
                break;
            case 'a':
                rl = atoi(argv[i+1]);
                if (ref_level<rl) {
                    ref_level = rl;
                }
                //+-10 is an arbitrary number to ensure the Bbox contains
                //the entire input mesh
                rr = new RefinementAllRegion(rl);
                
                //see if force rotation enable
                if (argv[i][2]=='r') {
                    rr->forceInputRotation();
                }
                
                all_regions.push_back(rr);
                i++;
                break;
            case 's':
                rl = atoi(argv[i+1]);
                if (ref_level<rl) {
                    ref_level = rl;
                }
                rr = new RefinementInputSurfaceRegion(rl);
                
                //see if force rotation enable
                if (argv[i][2]=='r') {
                    rr->forceInputRotation();
                }
                
                all_regions.push_back(rr);
                i++;
                break;
            case 'b':
                unsigned short max_reg;
                max_reg= Services::readRefinementRegions(argv[i+1],all_regions);
                if (ref_level<max_reg) {
                    ref_level = max_reg;
                }
                i++;
                break;
            case 'r':
                rl = atoi(argv[i+2]);
                Services::readSurfaceRefinementRegion(argv[i+1],all_regions,rl);
                if (ref_level<rl) {
                    ref_level = rl;
                }
                i+=2;
                break;
            case 'f':
                rl = atoi(argv[i+1]);
                if (ref_level<rl) {
                    ref_level = rl;
                }
                //+-10 is an arbitrary number to ensure the Bbox contains
                //the entire input mesh
                rr = new RefinementFunctionRegion(rl);
                
                //see if force rotation enable
                if (argv[i][2]=='r') {
                    rr->forceInputRotation();
                }
                
                all_regions.push_back(rr);
                i++;
                break;
            case 'w':
                rl = atoi(argv[i+2]);
                Services::readDrawingRefinementRegion(argv[i+1],all_regions,rl);
                if (ref_level<rl) {
                    ref_level = rl;
                }
                i+=2;
                break;
            case 'c':
                Quadrant_start = true;
                Services::ReadQuadMesh(argv[i+1], oct_points, oct_Quadrants,
                                       oct_edges,oct_ele_link,gt,cminrl,omaxrl);
                /*if (ref_level<omaxrl) {
                 ref_level = omaxrl;
                 }*/
                i++;
                break;
            case 'l':
                if (Quadrant_start) {
                    Services::ReadQuadrantList(argv[i+1],roctli,oct_ele_link);
                    /*list<unsigned int>::iterator oeiter;
                    for (oeiter=roctli.begin(); oeiter!=roctli.end(); oeiter++) {
                        rl = oct_Quadrants[*oeiter].getRefinementLevel();
                        if (ref_level<=rl) {
                            ref_level = rl+1;
                        }
                    }*/
                }
                else {
                    cerr << "Warning: option -l needs a previously provided Quadrant";
                    cerr << " mesh (option -c) skipping\n";
                }
                i++;
                break;
            // ----- Modificado por Joaquin Fierro --------------
            case 'h':
                Aliasing = true;
                break;
            // ----- Fin modificacion -------------
            case 'e':
                debugging = true;
                break;
            case 'n':
                mSampleSize = atoi(argv[i+1]);
                sampleSizeGiven = true;
                i++;
                break;
            default:
                cerr << "Warning: unknown option " << argv[i] << " skipping\n";
                break;
        }
    }
    
    //cout << "max target rl: " << ref_level << endl;
    
    if (!in_name_given) {
        cerr << "No input domain surface mesh provided. Aborting\n";
        list<RefinementRegion *>::iterator rriter;
        for (rriter = all_regions.begin(); rriter!=all_regions.end(); rriter++) {
            delete *rriter;
        }
        exit (EXIT_FAILURE);
    }
	
	//give default output name if non is provided
	if (!out_name_given) {
		unsigned int last_point = in_name.find_last_of(".");
		out_name = in_name.substr(0,last_point);
	}

    // Uncomment this if you want to export input as .poly file
    //Services::WritePolyFile(out_name,inputs);
	
    cout << "  Starting generation/refinement\n";
    auto start_time = chrono::high_resolution_clock::now();
    
    //Generate the mesh following the above constraints.
	Clobscode::Mesher mesher;
    std::shared_ptr<Clobscode::FEMesh> output;

    if (vfThreshold >= 0.0) {
        if (!useTusqh) {
            cerr << "Warning: -V only applies to the TUSQH pipeline (-T); ignored\n";
        }
        if (!joinThresholdGiven) subgridJoinThreshold = vfThreshold;
        if (!sampleSizeGiven) mSampleSize = 4;
        cout << "Tusqh volume-fraction threshold " << vfThreshold
             << " (sub-cell threshold " << subgridJoinThreshold
             << ", " << mSampleSize << "x" << mSampleSize
             << " samples per cell)\n";
    }
    mesher.setVolumeFractionThreshold(useTusqh ? vfThreshold : -1.0);
    mesher.setUniformGrid(useTusqh && uniformGrid);
    mesher.setRootCells(rootCells);
    mesher.setCoarsen(useTusqh && coarsen);
    mesher.setPinchMode(useSubgrid ? pinchDetectionMode : 0);
    
    //Boundary: add in first position a Region dedicated to handle correctly the boundary
    //see if force rotation enable
    rl=0; //5; //std::numeric_limits<unsigned short>::max()
    RefinementBoundaryRegion *rb =new RefinementBoundaryRegion(inputs.at(0),rl);
    if (ref_level<rl) {
        ref_level = rl;
    }
    //    if (argv[i][2]=='r') {
    //        rb->forceInputRotation();
    //    }
    all_regions.push_front(rb);
    
    // and next proceed with mesh generation or refinement
    if (!Quadrant_start) {

        output = mesher.generateMesh(inputs.at(0),ref_level,out_name,all_regions,
                                     debugging,mSampleSize,decoration,
                                     useTusqh,tusqhSampleSize,refineOnEdgeIntersect,
                                     tusqhExtraResolveDepth,Aliasing,
                                     useSubgrid,subgridSampleSize,
                                     subgridJoinThreshold,subgridMinComponentCells);
    }
    else {
        mesher.setInitialState(oct_points,oct_Quadrants,oct_edges);
        if (omaxrl<ref_level) {
            omaxrl = ref_level;
        }
        output = mesher.refineMesh(inputs.at(0),ref_level,out_name,roctli,all_regions,gt,
                                   cminrl,omaxrl,debugging,mSampleSize,decoration,
                                   useTusqh,tusqhSampleSize,refineOnEdgeIntersect,
                                   tusqhExtraResolveDepth,Aliasing,
                                   useSubgrid,subgridSampleSize,
                                   subgridJoinThreshold,subgridMinComponentCells);
    }
    
    auto gen_time = chrono::high_resolution_clock::now();
    cout << "  Generation done in " << std::chrono::duration_cast<chrono::milliseconds>(gen_time-start_time).count();
    cout << " ms"<< endl;
    
    if (getfem) {
        Services::WriteMeshGetfem(out_name,output);
    }

    if (gmshformat) {
        Services::WriteGMSH(out_name,output);
    }

    if (vtkformat) {
        Services::WriteVTK(out_name,output);
        Services::WritePolyVTK(out_name,inputs);
    }

    if (m3dfor) {
        Services::WriteOutputMesh(out_name,output);
    }
    if (mvmfor) {
        Services::WriteMixedVolumeMesh(out_name,output);
    }
    if (offfor) {
        Services::WriteOFF(out_name,output);
    }

    auto end_time = chrono::high_resolution_clock::now();
    cout << "  Write done in " << std::chrono::duration_cast<chrono::milliseconds>(end_time-gen_time).count();
    cout << " ms"<< endl;
    cout << "  All done in " << std::chrono::duration_cast<chrono::milliseconds>(end_time-start_time).count();
    cout << " ms"<< endl;

    // printing Histogram
    if (decoration) {
        Services::WriteHistogram(out_name,output);
    }

    // ---- Append stats row to output/results.csv ----
    {
        double gen_ms   = (double)std::chrono::duration_cast<chrono::milliseconds>(gen_time-start_time).count();
        double write_ms = (double)std::chrono::duration_cast<chrono::milliseconds>(end_time-gen_time).count();
        double all_ms   = (double)std::chrono::duration_cast<chrono::milliseconds>(end_time-start_time).count();

        Clobscode::RunStats stats = computeDerivedStats(output, mesher,
                                                        gen_ms, write_ms, all_ms);
        stats.in_name  = in_name;
        stats.out_name = out_name;
        {
            auto t = std::chrono::system_clock::now();
            std::time_t tt = std::chrono::system_clock::to_time_t(t);
            char buf[32];
            std::strftime(buf, sizeof(buf), "%Y-%m-%dT%H:%M:%S", std::localtime(&tt));
            stats.timestamp = buf;
        }

        // Build the flag vector in the exact order declared by
        // RunStats::columnNames() (positions 3..15).
        std::vector<std::pair<std::string,std::string>> flags;
        flags.emplace_back("ref_level", std::to_string((int)ref_level));
        flags.emplace_back("decoration", decoration ? "1" : "0");
        flags.emplace_back("mSampleSize", std::to_string((int)mSampleSize));
        flags.emplace_back("useTusqh", useTusqh ? "1" : "0");
        flags.emplace_back("tusqhSampleSize", std::to_string((int)tusqhSampleSize));
        flags.emplace_back("refineOnEdgeIntersect", refineOnEdgeIntersect ? "1" : "0");
        flags.emplace_back("tusqhExtraResolveDepth", std::to_string((int)tusqhExtraResolveDepth));
        flags.emplace_back("useSubgrid", useSubgrid ? "1" : "0");
        flags.emplace_back("subgridSampleSize", std::to_string((int)subgridSampleSize));
        {
            char fbuf[32];
            std::snprintf(fbuf, sizeof(fbuf), "%.6g", subgridJoinThreshold);
            flags.emplace_back("subgridJoinThreshold", fbuf);
        }
        flags.emplace_back("subgridMinComponentCells", std::to_string((int)subgridMinComponentCells));
        flags.emplace_back("pinchDetectionMode", std::to_string((int)pinchDetectionMode));
        flags.emplace_back("Aliasing", Aliasing ? "1" : "0");

        Services::AppendStatsCSV("output/results.csv", stats, flags);
    }

    list<RefinementRegion *>::iterator rriter;
    for (rriter = all_regions.begin(); rriter!=all_regions.end(); rriter++) {
        delete *rriter;
    }

	return EXIT_SUCCESS;
}

