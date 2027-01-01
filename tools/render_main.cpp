/**
 * @file render_main.cpp
 * @brief CLI tool rendering a sites file to deterministic SVG (Spec 07 R6 / FM1).
 */
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

#include "fortune/clip.hpp"
#include "fortune/fortune.hpp"
#include "geo/point.hpp"
#include "oracle/bowyer_watson.hpp"
#include "viz/render.hpp"

namespace {

bool validate_cli_path(const std::string& raw, std::string& err) {
    if (raw.empty() || raw.find('\0') != std::string::npos) {
        err = "invalid empty or NUL-containing path";
        return false;
    }
    const std::filesystem::path p(raw);
    for (const auto& part : p) {
        if (part == "..") {
            err = "path traversal component '..' is not allowed: " + raw;
            return false;
        }
    }
    return true;
}

bool parse_sites_file(const std::string& path, std::vector<geo::Point2>& out, std::string& err) {
    if (!validate_cli_path(path, err)) {
        return false;
    }
    std::ifstream in(path);
    if (!in.is_open()) {
        err = "cannot open input file: " + path;
        return false;
    }

    std::string line;
    int line_no = 0;
    while (std::getline(in, line)) {
        ++line_no;
        const auto first = line.find_first_not_of(" \t\r\n");
        if (first == std::string::npos || line[first] == '#') {
            continue;
        }
        std::istringstream iss(line);
        double x = 0.0;
        double y = 0.0;
        std::string extra;
        if (!(iss >> x >> y) || (iss >> extra) || !std::isfinite(x) || !std::isfinite(y)) {
            err = "malformed coordinate at line " + std::to_string(line_no);
            return false;
        }
        out.push_back(geo::Point2{x, y});
    }
    if (in.bad()) {
        err = "read error while parsing input file: " + path;
        return false;
    }
    return true;
}

}  // namespace

int main(int argc, char** argv) {
    if (argc < 3) {
        std::cerr << "usage: render_main <sites_file> <output.svg> [--overlay]\n";
        return EXIT_FAILURE;
    }

    const std::string input_path = argv[1];
    const std::string output_path = argv[2];
    bool overlay = false;
    for (int i = 3; i < argc; ++i) {
        const std::string arg = argv[i];
        if (arg == "--overlay") {
            overlay = true;
        } else {
            std::cerr << "unknown option: " << arg << "\n";
            return EXIT_FAILURE;
        }
    }

    std::vector<geo::Point2> sites;
    std::string err;
    if (!parse_sites_file(input_path, sites, err)) {
        std::cerr << "error: " << err << "\n";
        return EXIT_FAILURE;
    }

    fortune::BuildResult fres = fortune::build(sites);
    if (fres.status == fortune::BuildResult::Status::UnsupportedOverflow) {
        std::cerr << "error: Voronoi construction overflowed finite double\n";
        return EXIT_FAILURE;
    }

    if (!sites.empty()) {
        const auto box = fortune::clip::bounding_box(sites, fres.diagram);
        if (!box.has_value()) {
            std::cerr << "error: bounding box overflowed finite double\n";
            return EXIT_FAILURE;
        }
        fortune::clip::clip_to_box(sites, fres.diagram, *box);
    }

    viz::RenderOpts opts;
    std::string svg;
    if (overlay) {
        const oracle::BuildResult ores = oracle::triangulate(sites);
        if (ores.status == oracle::BuildResult::Status::UnsupportedOverflow) {
            std::cerr << "error: Delaunay oracle overflowed finite double\n";
            return EXIT_FAILURE;
        }
        svg = viz::render_overlay(fres.diagram, ores.tri, opts);
    } else {
        svg = viz::render_voronoi(fres.diagram, sites, opts);
    }

    if (!validate_cli_path(output_path, err)) {
        std::cerr << "error: " << err << "\n";
        return EXIT_FAILURE;
    }
    std::ofstream out(output_path, std::ios::binary);
    if (!out.is_open()) {
        std::cerr << "error: cannot open output file: " << output_path << "\n";
        return EXIT_FAILURE;
    }
    out << svg;
    out.close();
    if (!out.good()) {
        std::cerr << "error: failed writing output file: " << output_path << "\n";
        return EXIT_FAILURE;
    }
    return EXIT_SUCCESS;
}
