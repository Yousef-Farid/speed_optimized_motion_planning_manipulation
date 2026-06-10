#include <iostream>
#include <vector>
#include "matplotlibcpp.h"

namespace plt = matplotlibcpp;

int main() {
    // Define data
    std::vector<double> x = {1, 2, 3, 4, 5};
    std::vector<double> y = {1, 4, 9, 16, 25};

    // Set font to Times New Roman and increase size
    plt::rcparams({{"font.family", "serif"}, {"font.serif", "Times New Roman"}, {"font.size", "14"}});

    // Plot with custom line color (red) and linewidth
    plt::plot(x, y, {{"color", "red"}, {"linewidth", "2.5"}});

    // Customize title and labels
    plt::title("Customized Plot", {{"fontsize", "18"}, {"color", "blue"}});
    plt::xlabel("X-axis", {{"fontsize", "14"}, {"color", "green"}});
    plt::ylabel("Y-axis", {{"fontsize", "14"}, {"color", "green"}});

    // Show plot
    plt::show();

    return 0;
}
