/**
 * @file svg_writer.cpp
 * @brief Implementation of deterministic SVG 1.1 text emitter using the classic "C" locale.
 */
#include "viz/svg_writer.hpp"

#include <iomanip>
#include <locale>

namespace viz {

SvgWriter::SvgWriter() {
    out_.imbue(std::locale::classic());
    out_ << std::fixed << std::setprecision(3);
}

void SvgWriter::open(int width, int height) {
    out_ << "<?xml version=\"1.0\" encoding=\"UTF-8\"?>\n"
         << "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"" << width << "\" height=\""
         << height << "\" viewBox=\"0 0 " << width << " " << height << "\">\n"
         << "<rect x=\"0\" y=\"0\" width=\"" << width << "\" height=\"" << height
         << "\" fill=\"#ffffff\"/>\n";
}

void SvgWriter::rect(double x, double y, double w, double h, const char* stroke,
                     double stroke_width, const char* fill) {
    out_ << "<rect x=\"" << x << "\" y=\"" << y << "\" width=\"" << w << "\" height=\"" << h
         << "\" fill=\"" << fill << "\" stroke=\"" << stroke << "\" stroke-width=\"" << stroke_width
         << "\"/>\n";
}

void SvgWriter::line(double x1, double y1, double x2, double y2, const char* stroke,
                     double stroke_width, const char* dash) {
    out_ << "<line x1=\"" << x1 << "\" y1=\"" << y1 << "\" x2=\"" << x2 << "\" y2=\"" << y2
         << "\" stroke=\"" << stroke << "\" stroke-width=\"" << stroke_width << "\"";
    if (dash != nullptr) {
        out_ << " stroke-dasharray=\"" << dash << "\"";
    }
    out_ << "/>\n";
}

void SvgWriter::polyline(const std::vector<geo::Point2>& pts, const char* stroke,
                         double stroke_width, const char* dash) {
    if (pts.size() < 2) {
        return;
    }
    out_ << "<polyline fill=\"none\" stroke=\"" << stroke << "\" stroke-width=\"" << stroke_width
         << "\"";
    if (dash != nullptr) {
        out_ << " stroke-dasharray=\"" << dash << "\"";
    }
    out_ << " points=\"";
    for (std::size_t i = 0; i < pts.size(); ++i) {
        if (i > 0) {
            out_ << ' ';
        }
        out_ << pts[i].x << ',' << pts[i].y;
    }
    out_ << "\"/>\n";
}

void SvgWriter::circle(double cx, double cy, double r, const char* fill, const char* stroke,
                       double stroke_width) {
    out_ << "<circle cx=\"" << cx << "\" cy=\"" << cy << "\" r=\"" << r << "\" fill=\"" << fill
         << "\"";
    if (stroke != nullptr && stroke_width > 0.0) {
        out_ << " stroke=\"" << stroke << "\" stroke-width=\"" << stroke_width << "\"";
    }
    out_ << "/>\n";
}

void SvgWriter::close() {
    out_ << "</svg>\n";
}

}  // namespace viz
