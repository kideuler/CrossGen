#ifndef __VIEWER_MESHINGMODE_HXX__
#define __VIEWER_MESHINGMODE_HXX__

// MeshingMode.hxx -- the stages every method ends with.
//
// However a method gets to its blocks, what comes after them is the same: a
// quadrilateral mesh at a target edge length, and TMOP on it. Three bases, each
// with one more of the stages done than the one before it:
//
//   SmoothingMode   the last stage is TMOP on a mesh the mode has made.
//   MeshingMode     the last but one is that mesh, asked for at a size.
//   BlockMode       and the mesh is a BlockQuadMesh of a BlockDecomposition.
//
// Where a plain mode has compute(), one of these has computeStages() or, from
// MeshingMode on, computeBlocks() -- the stages that are its own -- and beside it
// the few functions that say what it has to offer. A method that makes a
// BlockDecomposition comes to this:
//
//     enum class FOOPhase { MeshOnly = 1, Blocks, QuadMesh, Smoothed };
//
//     class FOOMode : public StagedMode<FOOPhase, BlockMode> {
//     public:
//         using StagedMode::StagedMode;
//
//         const BlockDecomposition *decomposition() const override {
//             return phase_ >= Phase::Blocks && foo_ ? &foo_->blocks() : nullptr;
//         }
//         void draw() override {
//             if (drawMeshStages(showMaterialFill_)) return;   // the last two
//             drawMesh(*mesh_);
//             if (decomposition())
//                 drawBlockDecomposition(*decomposition(), 0.3 * avgEdge_, 3.0f);
//         }
//     protected:
//         void computeBlocks() override {
//             if (phase_ < Phase::Blocks || foo_) return;
//             unblock();
//             foo_.emplace(mesh_);
//         }
//     private:
//         std::optional<FOO> foo_;
//     };

#include <functional>
#include <optional>
#include <string>

#include "mesh/BlockDecomposition.hxx"
#include "mesh/BlockQuadMesh.hxx"
#include "mesh/QuadMesh.hxx"
#include "mesh/TMOP.hxx"
#include "viewer/Mode.hxx"

namespace viewer {

class SettingsDialog;

class SmoothingMode : public Mode {
public:
    using Mode::Mode;

    void compute() final;
    void advance() override;
    std::string nextLabel() const override;

    // TMOP's mesh at its stage, and the one it was given at the stage before.
    bool hasQuadMesh() const override { return stage() >= smoothStage() - 1 && haveFinishedMesh(); }
    mesh::QuadMesh quadMesh() const override;

protected:
    // ── what a mode provides ─────────────────────────────────────────────────
    // What compute() is in a plain mode: every stage up to the smoothing.
    virtual void computeStages() = 0;
    // The mesh TMOP is given. Always this one, never the last smoothed one, so
    // that a second setting is a fresh attempt.
    virtual bool haveFinishedMesh() const = 0;
    virtual mesh::QuadMesh finishedMesh(const mesh::QuadMesh::Options &o) const = 0;
    // What the log and the dialog call it.
    virtual std::string finishedMeshName() const { return "TFI mesh"; }

    // ── what it may change ───────────────────────────────────────────────────
    virtual TMOPSettings &tmopSettings() { return ws_.tmop(info().name, tmopDefaults()); }
    virtual TMOPSettings tmopDefaults() const { return {}; }
    virtual std::string tmopTitle() const { return info().name + " — TMOP smoothing"; }
    // "TMOP", or the number the stage goes by in the paper the method is from.
    virtual std::string tmopStage() const { return "TMOP"; }
    // Whether an element of negative area is a fold for TMOP to open, rather
    // than one written the other way round.
    virtual bool keepOrientation() const { return false; }
    // Whether the rows on corners and pillows say anything about this mesh.
    virtual bool tmopFindsCorners() const { return true; }
    virtual void adjustTMOP(mesh::TMOP::Options &, const mesh::QuadMesh &) const {}
    virtual std::string smoothedHint() const;

    // ── what it gets ─────────────────────────────────────────────────────────
    int  smoothStage() const { return stageCount(); }
    bool askTMOP();
    void runTMOP();

    // The mesh TMOP left, drawn in place of the finished one where it exists.
    std::optional<mesh::QuadMesh> smoothMesh_;
    bool wantSmooth_ = false;
};

class MeshingMode : public SmoothingMode {
public:
    using SmoothingMode::SmoothingMode;

    void advance() override;
    std::string nextLabel() const override;
    // "Mesh Again…" on 'e'. A mode with actions of its own adds them to these.
    std::vector<Action> actions() override;

protected:
    // ── what a mode provides ─────────────────────────────────────────────────
    virtual bool haveBlocks() const = 0;        // something a mesh can be made of
    virtual bool askMesh() = 0;                 // the dialog
    virtual void buildMesh() = 0;               // on the worker; drops the old mesh first
    // computeStages(), for the stages before the mesh.
    virtual void computeBlocks() = 0;
    void computeStages() final;

    // ── what it gets ─────────────────────────────────────────────────────────
    int meshStage() const { return stageCount() - 1; }
    // The dialog of the modes that mesh a decomposition, with `rows` under its
    // own for what a method's mesher asks besides.
    bool askBlockMesh(const BlockDecomposition &decomp, const std::string &title, const std::string &note = {},
                      const std::function<void(SettingsDialog &)> &rows = {});
    void reportBlockQuadMesh(const BlockQuadMesh &mesh, double ms);

    bool wantMesh_ = false;
};

class BlockMode : public MeshingMode {
public:
    using MeshingMode::MeshingMode;

    // What a mode provides: its blocks, or null until there are any.
    const BlockDecomposition *decomposition() const override = 0;
    // The key to the last two stages' picture. A mode with keys for its own
    // stages calls this one for those.
    std::vector<Legend> legends() const override;

protected:
    // ── what it may change ───────────────────────────────────────────────────
    virtual const BlockQuadMesh *blockMesh() const { return blockMesh_ ? &*blockMesh_ : nullptr; }
    virtual void makeBlockMesh(const BlockQuadMesh::Options &o) { blockMesh_.emplace(*decomposition(), o); }
    virtual void dropBlockMesh() { blockMesh_.reset(); }
    virtual BlockQuadMesh::Options blockMeshOptions() const;
    virtual std::string meshTitle() const { return info().name + " — quadrilateral mesh on the blocks"; }
    virtual std::string meshNote() const { return {}; }
    // Lines of the report that are this method's own, under the shared ones.
    virtual void reportMesh() {}

    bool haveBlocks() const override { return decomposition() && !decomposition()->blocks.empty(); }
    bool askMesh() override { return askBlockMesh(*decomposition(), meshTitle(), meshNote()); }
    void buildMesh() override;
    bool haveFinishedMesh() const override { return blockMesh() != nullptr; }
    mesh::QuadMesh finishedMesh(const mesh::QuadMesh::Options &o) const override {
        return mesh::QuadMesh::from(*blockMesh(), o);
    }

    // ── what it gets ─────────────────────────────────────────────────────────
    // The picture of the last two stages; false before them, or with no mesh to
    // show.
    bool drawMeshStages(bool materialFill) const;

private:
    std::optional<BlockQuadMesh> blockMesh_;
};

} // namespace viewer

#endif // __VIEWER_MESHINGMODE_HXX__
