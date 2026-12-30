#pragma once

namespace Themes {
    // How much larger (or smaller) the text size set in the desktop's or browser's preferences is than
    // that system's usual size: 1 when it has not been changed, or can't be told. GW's own default size
    // is multiplied by it. scaleHasText: the window system's display scale already includes the
    // desktop's text scaling, as X11's does, so only the font's own size is looked at.
    float systemTextRatio(bool scaleHasText);
}
