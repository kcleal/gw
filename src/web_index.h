// The index of a BAM shared by another GW is fetched one chromosome at a time in the web version, as a
// whole one is around 10 MB. Only for the web build, whose every C++ file includes this (deps/wasm/flags.mk),
// so that no use of an index can miss it and find no reads
#pragma once

#ifdef __EMSCRIPTEN__
#include <htslib/hts.h>
#include <htslib/sam.h>

namespace WebIndex {
    hts_idx_t* load(htsFile* fp, const char* path, const char* index);
    void destroy(hts_idx_t* index);
    hts_itr_t* query(const hts_idx_t* index, int tid, hts_pos_t start, hts_pos_t end);
    hts_itr_t* queryRegions(const hts_idx_t* index, sam_hdr_t* header, char** regions, unsigned int n);
}

#define sam_index_load(fp, path) WebIndex::load(fp, path, nullptr)
#define sam_index_load2(fp, path, index) WebIndex::load(fp, path, index)
#define hts_idx_destroy(index) WebIndex::destroy(index)
#define sam_itr_queryi(index, tid, start, end) WebIndex::query(index, tid, start, end)
#define sam_itr_regarray(index, header, regions, n) WebIndex::queryRegions(index, header, regions, n)
#endif
