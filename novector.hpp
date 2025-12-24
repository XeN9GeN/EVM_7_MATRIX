#pragma once
#include <vector>
#include "matrix.hpp"

class NVMatrix : public Matrix
{
    public:
        explicit NVMatrix(int n);
        NVMatrix operator+(const NVMatrix& other);
        NVMatrix& multScalar(float scalar);
        NVMatrix multiply(const NVMatrix& other);
        static NVMatrix inverse(NVMatrix& matrix, int iterations); // M = iterations
};
