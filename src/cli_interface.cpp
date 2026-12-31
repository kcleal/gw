//
// Created by Kez Cleal on 09/02/2025.
//

#include "cli_interface.h"
#include "gw_version.h"
#include <algorithm>
#include <filesystem>
#include <stdexcept>
#include <htslib/faidx.h>
#include <iostream>
#include <mutex>
#include <string>
#include "argparse.h"
#include "BS_thread_pool.h"
#include "bundle.h"
#include "cli_interface.h"
#include "glob_cpp.hpp"
#include "hts_funcs.h"
#include "plot_manager.h"
#include "themes.h"
#include "utils.h"

#include "termcolor.h"
#include "GLFW/glfw3.h"

#include <unistd.h>


void print_gw_banner() {
#if defined(_WIN32) || defined(_WIN64) || defined(__MSYS__)
    std::cout << "\n"
                     "  __________      __ \n"
 " /  _____/  \\    /  \\\n"
 "/   \\  __\\   \\/\\/   /\n"
 "\\    \\_\\  \\        / \n"
 " \\______  /\\__/\\  /  \n"
 "        \\/      \\/  " << GW_VERSION << std::endl;
#else
    std::cout << "\n"
                 "█▀▀ █ █ █\n"
                 "█▄█ ▀▄▀▄▀ v" << GW_VERSION << std::endl;
#endif
}


bool str_is_number(const std::string &s) {
    return !s.empty() && std::all_of(s.begin(), s.end(), ::isdigit);
}


// WIDTHxHEIGHT (or one number for both), or exits with a message naming the option
static Utils::Dims parsePositiveDims(std::string &s, const char* option) {
    Utils::Dims d = {0, 0};
    try {
        d = Utils::parseDimensions(s);
    } catch (...) {}
    if (d.x <= 0 || d.y <= 0) {
        std::cerr << "Error: " << option << " needs two numbers above zero such as 4x2, not '" << s << "'" << std::endl;
        std::exit(1);
    }
    return d;
}

CLIOptions CLIInterface::parseArguments(int argc, char* argv[], Themes::IniOptions& iopts) {
    CLIOptions options;

    iopts.readIni();
    options.useSession = false;

    static const std::vector<std::string> img_fmt = { "png", "pdf", "svg" };
    static const std::vector<std::string> img_themes = { "igv", "dark", "slate", "tide", "frost", "okabe", "okabe-light" };
    static const std::vector<std::string> links = { "none", "sv", "all" };

    argparse::ArgumentParser& program = options.program;

    program = argparse::ArgumentParser("gw", std::string(GW_VERSION));
    program.add_argument("--version")
            .action([](const std::string& value) {
                std::cout << GW_VERSION << std::endl;
                std::exit(0);
                return value;
            })
            .default_value(false)
            .implicit_value(true)
            .nargs(0)
            .help("Show version information");

    program.add_argument("genome")
            .default_value(std::string{""}).append()
            .help("Reference genome in .fasta format with .fai index file");
    program.add_argument("-b", "--bam")
            .default_value(std::string{""}).append()
            .help("Bam/cram alignment file. Repeat for multiple files stacked vertically");
    program.add_argument("-r", "--region")
            .append()
            .help("Region of alignment file to display in window, or the name of a gene. Repeat to horizontally split window into multiple regions");
    program.add_argument("-v", "--variants")
            .default_value(std::string{""}).append()
            .help("VCF/BCF/BED file to derive regions from. Can not be used with -i");
    program.add_argument("-i", "--images")
            .append()
            .help("Glob path to .png images to display e.g. '*.png'. Can not be used with -v");
    program.add_argument("-o", "--outdir")
            .append()
            .help("Output folder to save images");
    program.add_argument("-f", "--file")
            .append()
            .help("Output single image to file");
    program.add_argument("--ideogram")
            .append()
            .help("Ideogram bed file (uncompressed). Any bed file should work");
    program.add_argument("-n", "--no-show")
            .default_value(false).implicit_value(true)
            .help("No window: save an image, with -f. To use GW without a screen, see --serve-network");
    program.add_argument("-d", "--dims")
            .default_value(iopts.dimensions_str).append()
            .help("Image dimensions (px)");
    program.add_argument("-u", "--number")
            .default_value(iopts.number_str).append()
            .help("Images tiles to display (used with -v and -i)");
    program.add_argument("-t", "--threads")
            .default_value(iopts.threads).append().scan<'i', int>()
            .help("Number of threads to use");
    program.add_argument("--theme")
            .default_value(iopts.theme_str)
            .action([](const std::string& value) {
                if (std::find(img_themes.begin(), img_themes.end(), value) != img_themes.end()) { return value;}
                std::cerr << "Error: --theme not in {igv, dark, slate, tide, frost, okabe, okabe-light}" << std::endl;
                std::exit(1);
            }).help("Image theme igv|dark|slate|tide|frost|okabe|okabe-light");
    program.add_argument("--fmt")
            .default_value("png")
            .action([](const std::string& value) {
                if (std::find(img_fmt.begin(), img_fmt.end(), value) != img_fmt.end()) { return value;}
                std::cerr << "Error: --fmt not in {png, pdf, svg}" << std::endl;
                std::exit(1);
            }).help("Output file format png|pdf|svg");
    program.add_argument("--track")
            .default_value(std::string{""}).append()
            .help("Track to display at bottom of window BED/VCF/GFF3/GTF/BEGBID/BIGWIG. Repeat for multiple files stacked vertically");
    program.add_argument("--track-labels")
            .default_value(std::string{""})
            .help("Fields shown as feature labels on tracks, per file format e.g. 'VCF:INFO:SVTYPE,INFO:SVLEN;GTF:gene_name,gene_biotype'");
    program.add_argument("--parse-label")
            .default_value(iopts.parse_label).append()
            .help("Label to parse from vcf file (used with -v) e.g. 'filter' or 'info.SU' or 'qual'");
    program.add_argument("--vcf-filter")
            .default_value(std::string{""}).append()
            .help("Show only -v records matching FIELD OP VALUE, e.g. 'BD=FP,FN' (hap.py/vcfeval/Aardvark errors), 'QUAL>=30', 'FILTER=PASS', 'SVTYPE=DEL', 'TYPE=SNP'. Repeat, or join with '&&', to require several");
    program.add_argument("--labels")
            .default_value(iopts.labels).append()
            .help("Choice of labels to use. Provide as comma-separated list e.g. 'PASS,FAIL'");
    program.add_argument("--in-labels")
            .default_value(std::string{""}).append()
            .help("Input labels from tab-separated FILE (use with -v or -i)");
    program.add_argument("--out-vcf")
            .default_value(std::string{""}).append()
            .help("Output labelling results to vcf FILE (the -v option is required)");
    program.add_argument("--out-labels")
            .default_value(std::string{""}).append()
            .help("Output labelling results to tab-separated FILE (use with -v or -i)");
    program.add_argument("--session")
            .default_value(std::string{""}).append()
            .help("GW session file to load (.ini suffix)");
    program.add_argument("--start-index")
            .default_value(0).append().scan<'i', int>()
            .help("Start labelling from -v / -i index (zero-based)");
    program.add_argument("--resume")
            .default_value(false).implicit_value(true)
            .help("Resume labelling from last user-labelled variant");
    program.add_argument("--pad")
            .default_value(iopts.pad).append().scan<'i', int>()
            .help("Padding +/- in bp to add to each region from -v or -r");
    program.add_argument("--ylim")
            .default_value(iopts.ylim).append().scan<'i', int>()
            .help("Maximum y limit (depth) of reads in image");
    program.add_argument("--cov")
            .default_value(iopts.ylim).append().scan<'i', int>()
            .help("Maximum y limit of coverage track");
    program.add_argument("--font-size")
            .default_value(iopts.font_size).append().scan<'i', int>()
            .help("Font size for labels and text");
    program.add_argument("--min-chrom-size")
            .default_value(10000000).append().scan<'i', int>()
            .help("Minimum chromosome size for chromosome-scale images");
    program.add_argument("--no-indels", "--no-insertions")
            .default_value(false).implicit_value(true)
            .help("Insertions and small deletion gaps below --indel-length are not shown");
    program.add_argument("--no-edges")
            .default_value(false).implicit_value(true)
            .help("Edge colours are not shown");
    program.add_argument("--no-mismatches")
            .default_value(false).implicit_value(true)
            .help("Mismatches are not shown");
    program.add_argument("--no-soft-clips")
            .default_value(false).implicit_value(true)
            .help("Soft-clips are not shown");
    program.add_argument("--mods")
            .default_value(false).implicit_value(true)
            .help("Base modifications are shown");
    program.add_argument("--low-mem")
            .default_value(false).implicit_value(true)
            .help("Reduce memory usage: reads of regions over 100 kb are drawn without being kept");
    program.add_argument("--log2-cov")
            .default_value(false).implicit_value(true)
            .help("Scale coverage track to log2");
    program.add_argument("--split-view-size")
            .default_value(iopts.split_view_size).append().scan<'i', int>()
            .help("Max variant size before region is split into two smaller panes (used with -v only)");
    program.add_argument("--indel-length")
            .default_value(iopts.indel_length).append().scan<'i', int>()
            .help("Indels >= this length (bp) will have text labels");
    program.add_argument("--tlen-y").default_value(false).implicit_value(true)
            .help("Y-axis will be set to template-length (tlen) bp. Relevant for paired-end reads only");
    program.add_argument("--max-tlen")
            .default_value(iopts.max_tlen).append().scan<'i', int>()
            .help("Maximum tlen to display on plot");
    program.add_argument("--build-index")
            .default_value(false).implicit_value(true)
            .help("Build the index of any alignment, track or variant file that has none, then carry on");
    program.add_argument("--serve-network")
            .default_value(false).implicit_value(true)
            .help("Share the files with web browsers on other computers on your network, through a private link. No window is opened");
    program.add_argument("--serve-local")
            .default_value(false).implicit_value(true)
            .help("As --serve-network, but only this computer can open the link, or one with an SSH tunnel to it");
    program.add_argument("--port")
            .default_value(0).scan<'i', int>()
            .help("With --serve-network or --serve-local: the port to use. The default is the first free one from 8080");
    program.add_argument("--wait")
            .default_value(false).implicit_value(true)
            .help("Open an empty window and wait for input, without the genome chooser or startup hints. Useful when GW is driven by a server or another program");
    program.add_argument("--introns")
            .default_value(false).implicit_value(true)
            .help("Show splice-junction (intron) track for each loaded BAM on startup");
    program.add_argument("--splice-cluster-eps")
            .default_value(iopts.splice_cluster_eps).append().scan<'i', int>()
            .help("Max bp gap merged into one donor/acceptor when clustering introns");
    program.add_argument("--min-junction-reads")
            .default_value(iopts.min_junction_reads).append().scan<'i', int>()
            .help("Minimum reads supporting a junction before it is drawn");
    program.add_argument("--link")
            .default_value(iopts.link)
            .action([](const std::string& value) {
                if (std::find(links.begin(), links.end(), value) != links.end()) { return value;}
                return std::string{ "None" };
            }).help("Draw linking lines between these alignments");
    program.add_argument("--filter")
            .default_value(std::string{""}).append()
            .help("Filter to apply to all reads");
    program.add_argument("-c", "--command")
            .default_value(std::string{""}).append()
            .help("Apply command before drawing e.g. -c 'sort strand'");
    program.add_argument("--delay")
            .default_value(0).append().scan<'i', int>()
            .help("Minimum time in milliseconds between frames, for slow remote (ssh -X/-Y) connections");
    program.add_argument("--scale")
            .default_value(1.0f).scan<'g', float>()
            .help("Scale the interface (menus, buttons, text and spacing) by this factor, e.g. 1.5. By default it follows the size of the window");
    program.add_argument("--config")
            .default_value(false).implicit_value(true)
            .help("Display path of loaded .gw.ini config");

    options.showBanner = true;

    if (argc == 2 && (std::string(argv[1]) == "--help" || std::string(argv[1]) == "-h")) {
        std::cout << program.help().str() << std::endl;
        std::exit(0);
    }

    // check input for errors and merge input options with IniOptions
    try {
        program.parse_args(argc, argv);
    }
    catch (const std::runtime_error& err) {
        std::cerr << err.what() << std::endl;
        std::cerr << program;
        std::exit(1);
    }
    if (program.get<bool>("config")) {
        std::cout << iopts.ini_path << std::endl;
        std::exit(0);
    }

    // Reject missing local variant inputs before prompting for a genome or
    // creating a graphics window. URLs, stdin and image globs are opened later.
    if (program.is_used("--variants")) {
        for (const auto& path : program.get<std::vector<std::string>>("--variants")) {
            if (path == "-" || path.find("://") != std::string::npos ||
                (path.find_first_of("*?[") != std::string::npos &&
                 (Utils::endsWith(path, ".png") || Utils::endsWith(path, ".png'") || Utils::endsWith(path, ".png\"")))) {
                continue;
            }
            if (!std::filesystem::exists(path) || std::filesystem::is_directory(path)) {
                throw std::runtime_error("Error: variant file not found: " + path);
            }
        }
    }

    std::vector<std::string>& bamPaths = options.bamPaths;
    std::vector<std::string>& tracks = options.tracks;
    std::vector<Utils::Region>& regions = options.regions;

    if (program.is_used("-r")) {
        std::vector<std::string> regions_str;
        regions_str = program.get<std::vector<std::string>>("-r");
        for (size_t i=0; i < regions_str.size(); i++){
            regions.push_back(Utils::parseRegion(regions_str[i]));
        }
    }

    if (program.is_used("--session")) {
        iopts.session_file = program.get<std::string>("--session");
        options.useSession = true;
    }

    // check if bam/cram file provided as main argument
    std::string &genome = options.genome;
    genome = program.get<std::string>("genome");
    // With no genome GW opens its window and the reference is chosen there (or matched to the
    // data); only a run without a window still needs one up front.
    const bool windowed = !program.is_used("--no-show") && !program.is_used("--serve-network") && !program.is_used("--serve-local");
    if (Bundle::isBundle(genome)) {
        for (const char* other : {"--session", "--variants", "--images", "--bam", "--track", "--region"}) {
            if (!program.is_used(other)) continue;
            std::cerr << "Error: a bundle has its own files and regions, so it can not be opened with " << other << "\n";
            std::exit(1);
        }
        options.bundle = genome;
        genome.clear();
    }
    if (Utils::endsWith(genome, ".bam") || Utils::endsWith(genome, ".cram")) {
        const std::string alignmentPath = genome;
        HGW::guessRefGenomeFromBam(genome, iopts, bamPaths, regions);
        if (genome.empty() || genome == alignmentPath) {  // no genome in .gw.ini matched
            if (!windowed) {
                std::cerr << "Error: please provide a reference genome\n";
                std::exit(1);
            }
            if (bamPaths.empty()) bamPaths.push_back(alignmentPath);
            genome.clear();
        }
    }


    if (iopts.myIni["genomes"].has(genome)) {
        iopts.genome_tag = genome;
        genome = iopts.myIni["genomes"][genome];
    } else if (!options.genome.empty() && !Utils::is_file_exist(options.genome)) {
        std::cerr << "Loading remote genome" << std::endl;
    }

    if (program.is_used("--track")) {
        tracks = program.get<std::vector<std::string>>("--track");
        for (auto &trk: tracks){
            if (!Utils::isRemote(trk) && !Utils::is_file_exist(trk)) {
                std::cerr << "Error: track file does not exists - " << trk << std::endl;
                std::exit(-1);
            }
        }
    }

    if (program.is_used("-b")) {
        auto bamPaths_temp = program.get<std::vector<std::string>>("-b");
        for (auto &item : bamPaths_temp) {
            bamPaths.push_back(item);
            continue;
            if (std::filesystem::exists(item)) {
                bamPaths.push_back(item);
                std::cerr << item << std::endl;
            } else {
                std::vector<std::filesystem::path> glob_paths = glob_cpp::glob(item);
//#if defined(_WIN32) || defined(_WIN64)
//                std::sort(glob_paths.begin(), glob_paths.end());
//#else
//                std::sort(glob_paths.begin(), glob_paths.end(), compareNat);
//#endif
                for (auto &glob_item : glob_paths) {
                    bamPaths.push_back(glob_item.string());
                }
            }
        }
        // Infer the reference from the bam header against genomes registered in the
        // ini. Skip only when a session is actually being loaded - a session file
        // merely existing on disk must not veto inference.
        if (!options.useSession && !program.is_used("genome") && options.genome.empty() && !bamPaths.empty()) {
            HGW::guessRefGenomeFromBam(options.genome, iopts, bamPaths, regions);
            if (options.genome.empty()) {
                // The window can still open: the reference is matched or chosen there
                if (!windowed) std::exit(1);
            } else if (iopts.myIni["genomes"].has(options.genome)) {
                iopts.genome_tag = options.genome;
                options.genome = iopts.myIni["genomes"][genome];
            } else {
                std::cerr << "Error: could not find a reference genome\n";
            }
        }
    }

    std::string& outdir = options.outdir;
    if (program.is_used("-o")) {
        outdir = program.get<std::string>("-o");
        iopts.outdir = outdir;
        if (!std::filesystem::is_directory(outdir) || !std::filesystem::exists(outdir)) { // Check if src folder exists
            std::filesystem::create_directory(outdir); // create src folder
        }
    }

    if (program.is_used("-n")) {
        iopts.no_show = program.get<bool>("-n");
    }
    if (program.is_used("--serve-network") || program.is_used("--serve-local")) {
        if (program.is_used("--serve-network") && program.is_used("--serve-local")) {
            std::cerr << "Error: only --serve-network or --serve-local possible, not both\n";
            std::exit(1);
        }
        const int port = program.get<int>("--port");
        if (program.is_used("--port") && (port < 1 || port > 65535)) {
            std::cerr << "Error: --port must be from 1 to 65535\n";
            std::exit(1);
        }
        if (program.is_used("--images") || program.is_used("--session") || program.is_used("--file") || program.is_used("--outdir")) {
            std::cerr << "Error: sharing works with a genome, alignments (-b), tracks (--track) and variants (-v), not with --images, --session, --file or --outdir\n";
            std::exit(1);
        }
        if (options.genome.empty() && options.bundle.empty()) {
            std::cerr << "Error: sharing needs a reference genome; provide a genome path or tag\n";
            std::exit(1);
        }
    } else if (program.is_used("--port")) {
        std::cerr << "Error: --port goes with --serve-network or --serve-local\n";
        std::exit(1);
    }
    if (iopts.no_show && options.genome.empty() && options.bundle.empty() && !program.is_used("--images") && !program.is_used("--out-vcf")) {
        std::cerr << "Error: a reference genome is required with --no-show; provide a genome path or tag\n";
        std::exit(1);
    }

    if (program.is_used("--theme")) {
        iopts.custom_theme_enabled = false;
        iopts.theme_str = program.get<std::string>("--theme");
        if (iopts.theme_str == "dark") {
            iopts.theme = Themes::DarkTheme();
        } else if (iopts.theme_str == "igv") {
            iopts.theme = Themes::IgvTheme();
        } else if (iopts.theme_str == "slate") {
            iopts.theme = Themes::SlateTheme();
        } else if (iopts.theme_str == "tide") {
            iopts.theme = Themes::TideTheme();
        } else if (iopts.theme_str == "frost") {
            iopts.theme = Themes::FrostTheme();
        } else if (iopts.theme_str == "okabe") {
            iopts.theme = Themes::OkabeTheme();
        } else if (iopts.theme_str == "okabe-light") {
            iopts.theme = Themes::OkabeLightTheme();
        } else {
            std::cerr << "Error: unknown theme " << iopts.theme_str << std::endl;
            std::exit(-1);
        }
    }

    if (program.is_used("--dims")) {
        auto d = program.get<std::string>("--dims");
        iopts.dimensions = parsePositiveDims(d, "--dims");
    }

    if (program.is_used("-u")) {
        auto d = program.get<std::string>("-u");
        iopts.number = parsePositiveDims(d, "-u");
    }

    if (program.is_used("--indel-length")) {
        iopts.indel_length = program.get<int>("--indel-length");
    }

    if (program.is_used("--link")) {
        auto lnk = program.get<std::string>("--link");
        if (lnk == "none") {
            iopts.link_op = 0;
        } else if (lnk == "sv") {
            iopts.link_op = 1;
        } else if (lnk == "all") {
            iopts.link_op = 2;
        } else {
            std::cerr << "Link type not known [none/sv/all]\n";
            std::exit(-1);
        }
    }

    if (program.is_used("--threads")) {
        iopts.threads = program.get<int>("--threads");
    }
    if (program.is_used("--track-labels")) {
        iopts.track_label_parser_rules = program.get<std::string>("--track-labels");
    }
    if (program.is_used("--parse-label")) {
        iopts.parse_label = program.get<std::string>("--parse-label");
    }
    if (program.is_used("--labels")) {
        iopts.labels = program.get<std::string>("--labels");
    }
    if (program.is_used("--vcf-filter")) {
        for (const auto &f : program.get<std::vector<std::string>>("--vcf-filter")) {
            if (!f.empty()) iopts.vcf_filters.push_back(f);
        }
    }
    if (program.is_used("--ylim")) {
        iopts.ylim = program.get<int>("--ylim");
        if (iopts.ylim < 0) {
            std::cerr << "Error: --ylim must be 0 or more" << std::endl;
            std::exit(1);
        }
    }
    if (program.is_used("--pad")) {
        iopts.pad = program.get<int>("--pad");
    }
    if (program.is_used("--log2-cov")) {
        iopts.log2_cov = true;
    }
    if (program.is_used("--tlen-y")) {
        iopts.tlen_yscale = true;
    }
    if (program.is_used("--max-tlen")) {
        iopts.max_tlen = std::max(1, program.get<int>("--max-tlen"));
    }
    if (program.is_used("--low-mem")) {
        iopts.low_memory = std::min(iopts.low_memory, 100000);
    }
    if (program.is_used("--mods")) {
        iopts.parse_mods = true;
    }
    if (program.is_used("--split-view-size")) {
        iopts.split_view_size = program.get<int>("--split-view-size");
    }
    if (program.is_used("--cov")) {
        iopts.max_coverage = program.get<int>("--cov");
    }
    if (program.is_used("--font-size")) {
        iopts.font_size = std::max(1, program.get<int>("--font-size"));
        iopts.system_font_size = false;
    }
    if (program.is_used("--no-indels")) {
        iopts.small_indel_threshold = 0;
    }
    if (program.is_used("--no-edges")) {
        iopts.edge_highlights = 0;
    }
    if (program.is_used("--no-mismatches")) {
        iopts.snp_threshold = 0;
    }
    if (program.is_used("--no-soft-clips")) {
        iopts.soft_clip_threshold = 0;
    }

    if (program.is_used("--start-index")) {
        iopts.start_index = program.get<int>("--start-index");
    }

    if (program.is_used("--images") && program.is_used("--variants")) {
        std::cerr << "Error: only --images or --variants possible, not both" << std::endl;
        std::exit(-1);
    } else if (program.is_used("--images") && program.is_used("--no-show")) {
        std::cerr << "Error: only --images or --no-show possible, not both" << std::endl;
        std::exit(-1);
    }

    std::vector<std::string>& filters = options.filters;
    if (program.is_used("--filter")) {
        for (const auto &given : program.get<std::vector<std::string>>("--filter")) {
            for (const auto &f : Utils::split(given, ';')) filters.push_back(f);
        }
    }

    std::vector<std::string>& extra_commands = options.extra_commands;
    if (program.is_used("--command")) {
        extra_commands = program.get<std::vector<std::string>>("--command");
    }

    if (program.is_used("--splice-cluster-eps")) {
        iopts.splice_cluster_eps = program.get<int>("--splice-cluster-eps");
    }
    if (program.is_used("--min-junction-reads")) {
        iopts.min_junction_reads = program.get<int>("--min-junction-reads");
    }
    if (program.is_used("--introns") && program.get<bool>("--introns")) {
        // Queue one toggle per loaded BAM so the intron track appears on startup.
        int nbams = program.is_used("-b")
            ? (int)program.get<std::vector<std::string>>("-b").size() : 0;
        if (nbams == 0) nbams = 1;
        for (int i = 0; i < nbams; ++i) {
            extra_commands.push_back("introns " + std::to_string(i));
        }
    }

    {  // a gs:// file on the command line needs a token before it is opened
        bool gs = Utils::startsWith(options.genome, "gs://");
        for (const auto &v : {options.bamPaths, options.tracks}) {
            for (const auto &path : v) gs = gs || Utils::startsWith(path, "gs://");
        }
        std::string err;
        if (gs && !Utils::ensureGcsToken(err)) std::cerr << "Warning: " << err << std::endl;
    }

    return options;
}