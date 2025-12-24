#pragma once
#include <vector>
#include "matrix.hpp"

class VMatrix : public Matrix
{
    public:
        explicit VMatrix(int n);
        VMatrix operator+(const VMatrix& other);
        VMatrix& multScalar(float scalar);
        VMatrix multiply(const VMatrix& other);
        static VMatrix inverse(VMatrix& matrix, int iterations); // M = iterations
};
