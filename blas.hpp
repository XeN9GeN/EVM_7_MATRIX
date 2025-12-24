#pragma once
#include <vector>
#include "matrix.hpp"

class BlasMatrix : public Matrix
{
    public:
        explicit BlasMatrix(int n);
        BlasMatrix operator+(const BlasMatrix& other);
        BlasMatrix& multScalar(float scalar);
        BlasMatrix multiply(const BlasMatrix& other);
        static BlasMatrix inverse(BlasMatrix& matrix, int iterations); // M = iterations
};
