//
// Undo and redo of interactive changes.
//
// A change is found by comparing the plot with a baseline when a scope closes: a command, a key
// press, a mouse click or an edited widget. Only the fields that differ are kept, as a Step whose
// values are swapped with the live ones to undo it, and swapped again to redo it.
//
// Nothing here runs per frame. GwPlot::undo is null unless the interactive UI is running, so the
// cost for headless plotting is a null check per command.
//

#pragma once

#include <memory>
#include <string>

#include "htslib/hts.h"
#include "htslib/sam.h"

namespace Manager { class GwPlot; }
namespace HGW { class GwTrack; }

namespace Undo {

    class History {
    public:
        explicit History(Manager::GwPlot* plot);
        ~History();

        // Accept the current state without making a step: panning, zooming, dragging, or any change
        // made since the last scope closed. Called when a scope opens.
        void absorb();

        enum Kind { COMMAND, KEY, CLICK, WIDGET };
        // Make a step from whatever changed since absorb(). An empty label is replaced by a
        // description of the changed fields.
        void commit(Kind kind, const std::string& label = "");

        // Nested commands are part of the outermost one
        void beginCommand();
        void endCommand(const std::string& command);

        // Mouse press and release. A dragged release is absorbed unless `keepDrag`.
        void pressed(double x, double y, bool keepDrag);
        void released(double x, double y, bool dragged);

        // Either side of the ImGui widgets of a frame. They only compare when a widget was pressed
        // or let go of; a widget that was dragged, such as a slider, makes no step.
        void beginWidgets();
        void endWidgets();

        // Return the label of the undone/redone step, or "" if there was none
        std::string undo();
        std::string redo();
        std::string undoLabel() const;
        std::string redoLabel() const;

        // Take over a file that is being closed, so that closing it can be undone. It is released
        // once no step refers to it.
        void keepBam(htsFile* file, sam_hdr_t* header, hts_idx_t* index, const std::string& path);
        void keepTrack(HGW::GwTrack& track);

        void clear();  // a new genome or session

    private:
        struct Impl;
        std::unique_ptr<Impl> impl;
    };

    // Scope of one command; does nothing when undo is off
    class CommandScope {
    public:
        CommandScope(const std::shared_ptr<History>& h, std::string command);
        ~CommandScope();
        CommandScope(const CommandScope&) = delete;
        CommandScope& operator=(const CommandScope&) = delete;
    private:
        std::shared_ptr<History> history;
        std::string text;
    };

}
