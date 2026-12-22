#pragma once
#include <cmath>
#include <algorithm>

double minmod(double theta){
    return std::max(0.0, std::min(1.0, theta));
}

double vanLeer(double theta){
    return (theta + std::abs(theta))/(1.0 + std::abs(theta));
}

double superbee(double theta){
    return std::max(0.0, std::max(std::min(2.0*theta, 1.0), std::min(theta, 2.0)));
}

double MC(double theta){
    return std::max(0.0, std::min(std::min(2.0*theta, 0.5*(1.0+theta)), 2.0));
}