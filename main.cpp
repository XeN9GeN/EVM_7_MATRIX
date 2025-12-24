#include <iostream>
#include <chrono>
#include <string>
#include "blas.hpp"
#include "novector.hpp"
#include "vector.hpp"

void test_NoVectorMat(int N, int M)
{
    NVMatrix matrix(N);
    matrix.fill();

    auto start = std::chrono::high_resolution_clock::now();

    NVMatrix InvMatrix = NVMatrix::inverse(matrix, M);

    auto end = std::chrono::high_resolution_clock::now();
    const double duration = std::chrono::duration_cast<std::chrono::duration<double>>(end - start).count();

    //NVMatrix I(N);
    //I.fillIdentity();

    //NVMatrix Check = matrix.multiply(InvMatrix);
    //float error = Check.calcDiff(I);

    std::cout << "============= NO VECTORIZATION =============\n";
    std::cout << "Time: " << duration << " s\n";
    //std::cout << "Error ||A*A^{-1} - I|| = " << error << "\n\n";

}

void test_VectorMat(int N, int M)
{
    VMatrix matrix(N);
    matrix.fill();

    auto start = std::chrono::high_resolution_clock::now();

    VMatrix InvMatrix = VMatrix::inverse(matrix, M);

    auto end = std::chrono::high_resolution_clock::now();
    std::chrono::duration<float> duration = end - start;

    //VMatrix I(N);
    //I.fillIdentity();

    //VMatrix Check = matrix.multiply(InvMatrix);
    //float error = Check.calcDiff(I);
    std::cout << "============= VECTORIZATION =============\n";
    std::cout << "Time: " << duration.count() << " s\n";
    //std::cout << "Error ||A*A^{-1} - I|| = " << error << "\n\n";

}
 
void test_BlasMat(int N, int M)
{
    BlasMatrix matrix(N);
    matrix.fill();

    auto start = std::chrono::high_resolution_clock::now();

    BlasMatrix InvMatrix = BlasMatrix::inverse(matrix, M);

    auto end = std::chrono::high_resolution_clock::now();
    std::chrono::duration<float> duration = end - start;

    //BlasMatrix I(N);
    //I.fillIdentity();

    //BlasMatrix Check = matrix.multiply(InvMatrix);
    //float error = Check.calcDiff(I);

    std::cout << "============= BLAS =============\n";
    std::cout << "Time: " << duration.count() << " s\n";
    //std::cout << "Error ||A*A^{-1} - I|| = " << error << "\n\n";
}

int main(int argc, char** argv)
{
    int N = 2048;
    int M = 10;

    if (argc == 3)
    {
        N = std::stoi(argv[1]);
        M = std::stoi(argv[2]);
    }

    test_NoVectorMat(N, M);
    test_VectorMat(N, M);
    test_BlasMat(N, M);
}
