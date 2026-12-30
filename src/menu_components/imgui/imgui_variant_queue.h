// imgui_variant_queue.h
// Working through a variant file in the order the Variants table shows it, its filter and sort
// included: next and previous, the next variant without a label, and how many are labelled.
#pragma once

#include <cstddef>
#include <string>

namespace Manager { class GwPlot; }

namespace Menu {

    // Whether the table of the current variant file is filtered or sorted, and so whether stepping
    // follows its order rather than the file's
    bool variantOrderSet(Manager::GwPlot* plot);

    // For the step arrows: is there a variant on either side of the one in the alignment view?
    struct VariantNeighbours {
        bool filtered{false};
        bool previous{false}, next{false};
    };
    VariantNeighbours variantNeighbours(Manager::GwPlot* plot);

    // Both return true when they moved. When false, variantQueueMessage() says why: the end of the
    // list, or more of the file is to be read, a slice per frame, and the move follows by itself
    bool stepInVariantOrder(Manager::GwPlot* plot, int delta);
    bool goToNextUnlabelled(Manager::GwPlot* plot);
    const std::string& variantQueueMessage();
    // What the buttons and N do: the 'next-unlabelled' command, with its answer over the plot only.
    // It does not open the output window, nor become the command that CTRL + R repeats
    void pressNextUnlabelled(Manager::GwPlot* plot, bool& redraw);

    // How many of the variants listed were labelled by hand, here or in the label file loaded
    struct VariantProgress {
        size_t labelled{0}, listed{0};
        bool complete{false};  // the whole file is read; else the numbers are those so far
    };
    VariantProgress variantProgress(Manager::GwPlot* plot);

    // Each frame: carries on with a move that waits for the file, and shows the queue's messages
    void updateVariantQueue(Manager::GwPlot* plot, bool& redraw);

}  // namespace Menu
