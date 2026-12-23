// Starting a PDF document, for the places that export one
#pragma once

#include "include/core/SkDocument.h"
#include "include/core/SkStream.h"
#include "include/docs/SkPDFDocument.h"

namespace PdfExport {
    // Newer Skia stops the program unless it is given JPEG functions or told there are none. Plots have
    // no JPEG images. Older versions do not have the setting
    template <typename Metadata>
    auto allowNoJpegs(Metadata &m, int) -> decltype((void)(m.allowNoJpegs = true)) { m.allowNoJpegs = true; }
    template <typename Metadata>
    void allowNoJpegs(Metadata &, long) {}

    inline sk_sp<SkDocument> makeDocument(SkWStream *stream) {
        SkPDF::Metadata metadata;
        allowNoJpegs(metadata, 0);
        return SkPDF::MakeDocument(stream, metadata);
    }
}
