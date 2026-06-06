#include "mesh2faust.h"

// Vega
#include "objMesh.h"
#include "StVKElementABCDLoader.h"
#include "StVKStiffnessMatrix.h"
#include "generateMassMatrix.h"
#include "tetMesh.h"
#include "tetMesher.h"

// Spectra
#include <Spectra/MatOp/SparseSymMatProd.h>
#include <Spectra/MatOp/SymShiftInvert.h>
#include <Spectra/SymGEigsShiftSolver.h>

#include <iostream>
#include <memory>
#include <sstream>

using namespace std;

m2f::ModalModel m2f::mesh2modal(TetMesh *volumetricMesh, MaterialProperties material, CommonArguments args) {
    if (!volumetricMesh) {
        cerr << "[mesh2faust] Error: null volumetric mesh passed to mesh2modal.\n";
        return {};
    }
    if (volumetricMesh->getNumVertices() == 0) {
        cerr << "[mesh2faust] Error: volumetric mesh has no vertices.\n";
        return {};
    }
    if (volumetricMesh->getNumElements() == 0) {
        cerr << "[mesh2faust] Error: volumetric mesh has no elements.\n";
        return {};
    }

    if (args.debugMode) cout << "Creating and computing mass matrix\n";

    SparseMatrix *rawMassMatrix = nullptr;
    try {
        GenerateMassMatrix::computeMassMatrix(volumetricMesh, &rawMassMatrix, true);
    } catch (const std::exception &e) {
        cerr << "[mesh2faust] Error computing mass matrix: " << e.what() << "\n";
        return {};
    }
    if (!rawMassMatrix) {
        cerr << "[mesh2faust] Error: mass matrix computation returned null.\n";
        return {};
    }
    std::unique_ptr<SparseMatrix> massMatrix{rawMassMatrix};

    if (args.debugMode) cout << "Creating and computing stiffness matrix\n";

    std::unique_ptr<StVKElementABCD> precomputedIntegrals;
    try {
        precomputedIntegrals.reset(StVKElementABCDLoader::load(volumetricMesh));
    } catch (const std::exception &e) {
        cerr << "[mesh2faust] Error loading StVK element integrals: " << e.what() << "\n";
        return {};
    }
    if (!precomputedIntegrals) {
        cerr << "[mesh2faust] Error: StVK element integral loading returned null.\n";
        return {};
    }

    StVKInternalForces internalForces{volumetricMesh, precomputedIntegrals.get()};
    SparseMatrix *rawStiffnessMatrix = nullptr;
    StVKStiffnessMatrix stiffnessMatrixClass{&internalForces};
    try {
        stiffnessMatrixClass.GetStiffnessMatrixTopology(&rawStiffnessMatrix);
    } catch (const std::exception &e) {
        cerr << "[mesh2faust] Error computing stiffness matrix topology: " << e.what() << "\n";
        return {};
    }
    if (!rawStiffnessMatrix) {
        cerr << "[mesh2faust] Error: stiffness matrix topology returned null.\n";
        return {};
    }
    std::unique_ptr<SparseMatrix> stiffnessMatrix{rawStiffnessMatrix};

    const int vertexDim = 3;
    const int numVertices = volumetricMesh->getNumVertices();
    double *zero = (double *)calloc(numVertices * vertexDim, sizeof(double));
    stiffnessMatrixClass.ComputeStiffnessMatrix(zero, stiffnessMatrix.get());

    free(zero);
    // Release precomputedIntegrals before internalForces goes out of scope to
    // avoid any access through the dangling pointer internalForces holds internally.
    precomputedIntegrals.reset();

    // Copy Vega sparse matrices to Eigen, then immediately free the Vega matrices
    // so they don't stay allocated across the expensive eigenvalue solve below.
    const int n = stiffnessMatrix->Getn();
    Eigen::SparseMatrix<double> K(n, n), M(n, n);
    {
        vector<Eigen::Triplet<double>> K_triplets, M_triplets;
        K_triplets.reserve(stiffnessMatrix->GetNumEntries());
        M_triplets.reserve(massMatrix->GetNumEntries());
        for (int i = 0; i < stiffnessMatrix->GetNumRows(); ++i) {
            for (int j = 0; j < stiffnessMatrix->GetRowLength(i); ++j) {
                K_triplets.push_back({i, stiffnessMatrix->GetColumnIndex(i, j), stiffnessMatrix->GetEntry(i, j)});
            }
        }
        for (int i = 0; i < massMatrix->GetNumRows(); ++i) {
            for (int j = 0; j < massMatrix->GetRowLength(i); ++j) {
                M_triplets.push_back({i, massMatrix->GetColumnIndex(i, j), massMatrix->GetEntry(i, j)});
            }
        }
        K.setFromTriplets(K_triplets.begin(), K_triplets.end());
        M.setFromTriplets(M_triplets.begin(), M_triplets.end());
    } // K_triplets, M_triplets freed here

    massMatrix.reset();
    stiffnessMatrix.reset();

    return mesh2modal(M, K, numVertices, vertexDim, material, args);
}

m2f::Response m2f::mesh2faust(TetMesh *volumetricMesh, MaterialProperties material, CommonArguments args) {
    auto modal = mesh2modal(volumetricMesh, material, args);
    auto faustDsp = modal2faust(modal, {args.modelName, args.freqControl});
    return {std::move(faustDsp), std::move(modal)};
}

m2f::ModalModel m2f::mesh2modal(
    const Eigen::SparseMatrix<double> &M,
    const Eigen::SparseMatrix<double> &K,
    int numVertices, int vertexDim,
    MaterialProperties material,
    CommonArguments args
) {
    const int femNModes = std::min(args.femNModes, numVertices * vertexDim - 1);

    /** Compute mass/stiffness eigenvalues and eigenvectors **/
    if (args.debugMode) {
        cout << "\nStarting the eigen solver.\n";
        cout << femNModes << " modes will be computed for FEM analysis.\n\n";
    }

    using OpType = Spectra::SymShiftInvert<double, Eigen::Sparse, Eigen::Sparse>;
    using BOpType = Spectra::SparseSymMatProd<double>;

    const int convergenceRatio = min(max(2 * femNModes + 1, 20), numVertices * vertexDim);
    const double sigma = pow(2 * M_PI * args.modesMinFreq, 2);
    OpType op(K, M);
    BOpType Bop(M);
    Spectra::SymGEigsShiftSolver<OpType, BOpType, Spectra::GEigsMode::ShiftInvert> eigs(op, Bop, femNModes, convergenceRatio, sigma);
    eigs.init();
    eigs.compute(Spectra::SortRule::LargestMagn, 1000, 1e-10, Spectra::SortRule::SmallestAlge);
    if (eigs.info() != Spectra::CompInfo::Successful) {
        cerr << "[mesh2faust] Error: eigenvalue solver did not converge (Spectra::CompInfo = "
             << static_cast<int>(eigs.info()) << "). "
             << "Try increasing --nfemmodes or adjusting --minmode/--maxmode.\n";
        return {};
    }

    const auto eigenvalues = eigs.eigenvalues();
    const auto eigenvectors = eigs.eigenvectors();

    /** Compute modes frequencies/gains/T60s **/
    if (args.debugMode) cout << "Computing modes ...\n\n";

    std::vector<float> modeFreqs(femNModes), modeT60s(femNModes);
    int lowestModeIndex = 0, highestModeIndex = 0;
    for (int mode = 0; mode < femNModes; ++mode) {
        if (eigenvalues[mode] > 1) { // Ignore very small eigenvalues
            // See Eqs. 1-12 in https://www.cs.cornell.edu/~djames/papers/DyRT.pdf for a derivation of the following.
            auto &v = eigenvectors.col(mode);
            double omega_i = sqrt(eigenvalues[mode]); // Undamped natural frequency, in rad/s
            // With good eigenvalue estimates, this should be near-equivalent:
            // double Mv = v.transpose() * M * v, Kv = v.transpose() * K * v, omega_i = sqrt(Kv / Mv);
            double xi_i = 0.5 * (material.alpha / omega_i + material.beta * omega_i); // Damping ratio
            double omega_i_hz = omega_i / (2 * M_PI);
            modeFreqs[mode] = omega_i_hz * sqrt(1 - xi_i * xi_i); // Damped natural frequency
            // T60 is the time for the mode's amplitude to decay by 60 dB.
            // 20 * log10(1000) = 60 dB -> After T60 time, the amplitude is 1/1000th of its initial value.
            // A change of basis gets us to the ln(1000) factor.
            // See https://ccrma.stanford.edu/~jos/st/Audio_Decay_Time_T60.html
            static const double LN_1000 = std::log(1000);
            modeT60s[mode] = LN_1000 / (xi_i * omega_i_hz); // Damping is based on the _undamped_ natural frequency.
        } else {
            modeFreqs[mode] = modeT60s[mode] = 0.0;
        }
        if (modeFreqs[mode] < args.modesMinFreq) ++lowestModeIndex;
        if (modeFreqs[mode] < args.modesMaxFreq) ++highestModeIndex;
    }

    // Adjust modes to include only the requested range.
    const int nModes = std::min(std::min(args.targetNModes, femNModes), highestModeIndex - lowestModeIndex);
    if (nModes <= 0) {
        cerr << "[mesh2faust] Warning: no modes found in frequency range ["
             << args.modesMinFreq << " Hz, " << args.modesMaxFreq << " Hz]. "
             << "Try widening --minmode/--maxmode or increasing --nfemmodes.\n";
        return {};
    }
    modeFreqs.erase(modeFreqs.begin(), modeFreqs.begin() + lowestModeIndex);
    modeFreqs.resize(nModes);
    modeT60s.erase(modeT60s.begin(), modeT60s.begin() + lowestModeIndex);
    modeT60s.resize(nModes);

    if (!args.exPos.empty()) args.nExPos = args.exPos.size();
    else if (args.nExPos == -1) args.nExPos = numVertices;
    args.nExPos = std::min(args.nExPos, numVertices);

    std::vector<std::vector<float>> gains(args.nExPos); // Mode gains by [exitation position][mode]
    for (int exPos = 0; exPos < args.nExPos; ++exPos) { // For each excitation position
        // If exPos was provided, retrieve data. Otherwise, distribute excitation positions linearly.
        int evIndex = vertexDim * (exPos < args.exPos.size() ? args.exPos[exPos] : exPos * numVertices / args.nExPos);
        gains[exPos] = std::vector<float>(nModes);
        float maxGain = 0;
        for (int mode = 0; mode < nModes; ++mode) {
            float gain = 0;
            for (int vi = 0; vi < vertexDim; ++vi) gain += pow(eigenvectors(evIndex + vi, mode + lowestModeIndex), 2);

            gains[exPos][mode] = sqrt(gain);
            if (gains[exPos][mode] > maxGain) maxGain = gains[exPos][mode];
        }
        for (float &gain : gains[exPos]) gain /= maxGain;
    }

    return {std::move(modeFreqs), std::move(modeT60s), std::move(gains)};
}

m2f::Response m2f::mesh2faust(const char *objFileName, MaterialProperties material, CommonArguments args) {
    if (!objFileName || objFileName[0] == '\0') {
        cerr << "[mesh2faust] Error: no input file specified.\n";
        return {};
    }

    // Load mesh file.
    if (args.debugMode) cout << "Loading the mesh file...\n";

    std::unique_ptr<ObjMesh> objMesh;
    try {
        objMesh = std::make_unique<ObjMesh>(objFileName);
    } catch (const ObjMeshException &) {
        cerr << "[mesh2faust] Error: failed to load OBJ file \"" << objFileName << "\".\n";
        return {};
    } catch (const std::exception &e) {
        cerr << "[mesh2faust] Error: failed to load OBJ file \"" << objFileName
             << "\": " << e.what() << "\n";
        return {};
    }
    if (objMesh->getNumVertices() == 0) {
        cerr << "[mesh2faust] Error: mesh loaded from \"" << objFileName
             << "\" contains no vertices.\n";
        return {};
    }

    // Generate 3D volumetric mesh from obj mesh.
    if (args.debugMode) {
        cout << "\nGenerating a 3D mesh with the following material properties:"
             << "\n\tYoung's modulus: " << material.youngModulus
             << "\n\tPoisson's ratio: " << material.poissonRatio
             << "\n\tDensity: " << material.density
             << "\n\tRayleigh damping alpha: " << material.alpha
             << "\n\tRayleigh damping beta: " << material.beta
             << "\n\n";
    }

    // TODO: no way to prevent printing here (yet)
    TetMesh *volumetricMesh = TetMesher().compute(objMesh.get());
    if (!volumetricMesh) {
        cerr << "[mesh2faust] Error: tetrahedral mesher failed to produce a mesh from \""
             << objFileName << "\".\n";
        return {};
    }
    std::unique_ptr<TetMesh> volumetricMeshOwner{volumetricMesh};
    volumetricMesh->setSingleMaterial(material.youngModulus, material.poissonRatio, material.density);

    return mesh2faust(volumetricMesh, material, args);
}

std::string m2f::modal2faust(const ModalModel &model, DspGenArguments args) {
    const auto &freqs = model.modeFreqs;
    const auto &gains = model.modeGains;
    const auto &t60s = model.modeT60s;
    const auto nModes = freqs.size();
    const auto nExPos = gains.size();

    stringstream dsp;
    dsp << "import(\"stdfaust.lib\");\n\n"
        << args.modelName << "(" << (args.freqControl ? "freq," : "")
        << "exPos,t60Scale) = _ <: "
           "par(mode,nModes,pm.modeFilter(modeFreqs(mode),modesT60s(mode),"
           "modesGains(int(exPos),mode))) :> /(nModes)\n"
        << "with{\n"
        << "nModes = " << nModes << ";\n";
    if (nExPos > 1) dsp << "nExPos = " << nExPos << ";\n";

    dsp << "modeFreqsUnscaled(n) = ba.take(n+1,(";
    for (int mode = 0; mode < nModes; ++mode) {
        dsp << freqs[mode];
        if (mode < nModes - 1) dsp << ",";
    }
    dsp << "));\n";
    dsp << "modeFreqs(mode) = ";
    if (args.freqControl) dsp << "freq*modeFreqsUnscaled(mode)/modeFreqsUnscaled(0)";
    else dsp << "modeFreqsUnscaled(mode)";
    dsp << ";\n";

    dsp << "modesGains(p,n) = waveform{";
    for (int exPos = 0; exPos < gains.size(); ++exPos) {
        for (int mode = 0; mode < gains[exPos].size(); ++mode) {
            dsp << gains[exPos][mode];
            if (mode < nModes - 1) dsp << ",";
        }
        if (exPos < gains.size() - 1) dsp << ",";
    }
    dsp << "},int(p*nModes+n) : rdtable" << (args.freqControl ? " : select2(modeFreqs(n)<(ma.SR/2-1),0)" : "") << ";\n";

    dsp << "modesT60s(n) = t60Scale * ba.take(n+1,(";
    for (int mode = 0; mode < nModes; ++mode) {
        dsp << t60s[mode];
        if (mode < nModes - 1) dsp << ",";
    }
    dsp << "));\n";
    dsp << "};\n";

    return dsp.str();
}
