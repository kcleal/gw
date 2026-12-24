//
// Created by kez on 10/05/24.
//

#pragma once

#include <string>
#include <vector>
#include "plot_manager.h"

namespace Commands {

    // The var command's raw record output for an explicit Variant List row.
    bool var_record(Manager::GwPlot* p, int selectedRow, std::string& record);

    void run_command_map(Manager::GwPlot* p, std::string& command, std::ostream& out);

    // Every name a command can be typed as, for checking that each has help
    EXPORT std::vector<std::string> commandNames();

    // The Themes::GwPaint that 'colour NAME' sets, or -1
    EXPORT int colourFromName(const std::string& name);

}
