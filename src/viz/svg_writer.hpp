/**
 * @file svg_writer.hpp
 * @brief Lightweight, locale-independent deterministic SVG 1.1 text emitter (Spec 07).
 */
#ifndef DELAUNAY_FORTUNE_VIZ_SVG_WRITER_HPP
#define DELAUNAY_FORTUNE_VIZ_SVG_WRITER_HPP

#include <sstream>
#include <string>
#include <vector>

#include "geo/point.hpp"

namespace viz {

class SvgWriter {
  public:
    SvgWriter();

    void open(int width, int height);
    void rect(double x, double y, double w, double h, const char* stroke, double stroke_width,
              const char* fill = "none");
    void line(double x1, double y1, double x2, double y2, const char* stroke, double stroke_width,
              const char* dash = nullptr);
    void polyline(const std::vector<geo::Point2>& pts, const char* stroke, double stroke_width,
                  const char* dash = nullptr);
    void circle(double cx, double cy, double r, const char* fill, const char* stroke = "none",
                double stroke_width = 0.0);
    void close();

    std::string str() const { return out_.str(); }

  private:
    std::ostringstream out_;
};

}  // namespace viz

#endif  // DELAUNAY_FORTUNE_VIZ_SVG_WRITER_HPP
