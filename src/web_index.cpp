#ifdef __EMSCRIPTEN__
#include "web_index.h"
// The build includes the header first, so here the names have to be given back to HTSlib
#undef sam_index_load
#undef sam_index_load2
#undef hts_idx_destroy
#undef sam_itr_queryi
#undef sam_itr_regarray

#include <emscripten.h>

#include <string>
#include <unordered_map>

// Module.gwIndexParts has the address of each index that came in parts, by the BAM's path. Set by
// deps/wasm/online-files.mjs
EM_JS(int, gw_index_has_parts, (const char* path), {
    return Module.gwIndexParts && Module.gwIndexParts[UTF8ToString(path)] ? 1 : 0;
});

// Puts the part for a chromosome, or all of the index when tid is -1, in a file. False when it can not be had
EM_ASYNC_JS(int, gw_index_fetch, (const char* path, int tid, const char* target), {
    const url = Module.gwIndexParts[UTF8ToString(path)], file = UTF8ToString(target);
    for (let attempt = 0; attempt < 3; ++attempt) {
        try {
            const reply = await fetch(tid < 0 ? url : url + "?chrom=" + tid, {cache : "no-store", credentials : "same-origin"});
            if (!reply.ok) throw Error("HTTP " + reply.status);
            FS.writeFile(file, new Uint8Array(await reply.arrayBuffer()));
            return 1;
        } catch (error) {
            console.error("Could not read an index: " + error.message);
            await new Promise((done) => setTimeout(done, 300 * (attempt + 1)));
        }
    }
    return 0;
});

namespace WebIndex {

    struct Parts {
        std::string path;
        std::unordered_map<int, hts_idx_t*> loaded;  // -1 is the whole index
    };
    static std::unordered_map<const hts_idx_t*, Parts> partial;

    static hts_idx_t* part(Parts& p, int tid) {
        const auto whole = p.loaded.find(-1);
        if (whole != p.loaded.end()) return whole->second;
        const auto have = p.loaded.find(tid);
        if (have != p.loaded.end()) return have->second;
        const std::string file = "/tmp/gw-index-part.bai";
        if (!gw_index_fetch(p.path.c_str(), tid, file.c_str())) return nullptr;  // tried again next time
        hts_idx_t* index = hts_idx_load2(p.path.c_str(), file.c_str());
        EM_ASM({ try { FS.unlink(UTF8ToString($0)); } catch (ignored) {} }, file.c_str());
        if (index) p.loaded[tid] = index;
        return index;
    }

    hts_idx_t* load(htsFile* fp, const char* path, const char* index) {
        hts_idx_t* made = index ? sam_index_load2(fp, path, index) : sam_index_load(fp, path);
        if (made && gw_index_has_parts(path)) partial[made] = Parts{path, {}};
        return made;
    }

    void destroy(hts_idx_t* index) {
        const auto it = partial.find(index);
        if (it != partial.end()) {
            for (auto& p : it->second.loaded) hts_idx_destroy(p.second);
            partial.erase(it);
        }
        hts_idx_destroy(index);
    }

    hts_itr_t* query(const hts_idx_t* index, int tid, hts_pos_t start, hts_pos_t end) {
        const auto it = partial.find(index);
        if (it == partial.end() || tid < 0) return sam_itr_queryi(index, tid, start, end);
        const hts_idx_t* p = part(it->second, tid);
        return p ? sam_itr_queryi(p, tid, start, end) : nullptr;
    }

    hts_itr_t* queryRegions(const hts_idx_t* index, sam_hdr_t* header, char** regions, unsigned int n) {
        const auto it = partial.find(index);
        if (it == partial.end()) return sam_itr_regarray(index, header, regions, n);
        const hts_idx_t* p = part(it->second, -1);  // the regions can be on any chromosome
        return p ? sam_itr_regarray(p, header, regions, n) : nullptr;
    }
}
#endif
