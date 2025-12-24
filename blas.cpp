#include "blas.hpp"
#include <cblas.h>

BlasMatrix::BlasMatrix(int n) : Matrix(n) {}

BlasMatrix BlasMatrix::operator+(const BlasMatrix& other)
{
    BlasMatrix result(size);

    for (int i = 0; i < grid.size(); ++i)
    {
        result.grid[i] = grid[i] + other.grid[i];
    }

    return result;
}

BlasMatrix& BlasMatrix::multScalar(float scalar)
{
    cblas_sscal(grid.size(), scalar, grid.data(), 1);
    return *this;
}
//int N - колво элемов
//aplha - скаляр
//X - указатель на вектор
//incX - шаг между элемами

BlasMatrix BlasMatrix::multiply(const BlasMatrix& other)
{
    BlasMatrix result(size);

    // row-major, res=a*A*B +b*res
    cblas_sgemm(
        CblasRowMajor,                  // хранение по строкам
        CblasNoTrans,                   // A без транспонирования
        CblasNoTrans,                   // B без транспонирования
        size, size, size,               // рзамеры матриц res, A,B
        1.0f,                           // alpha
        grid.data(), size,              // A, lda=size
        other.grid.data(), size,        // B, ldb=size
        0.0f,                           // beta
        result.grid.data(), size        // C, ldc=size
    );

    return result;
}

BlasMatrix BlasMatrix::inverse(BlasMatrix& A, int M)
{
    BlasMatrix B = A;
    B.transpose();

    float norm_one = A.findMatrixOneNorm();
    float norm_inf = A.findMatrixInfNorm();
    B.multScalar(1.0f / (norm_one * norm_inf));

    BlasMatrix I(A.size);
    I.fillIdentity();

    BlasMatrix R = I + (B.multiply(A)).multScalar(-1.0f); // R = I - BA
    BlasMatrix inverted = I;

    BlasMatrix R_power = R;
    for (int k = 1; k < M; k++)
    {
        inverted = inverted + R_power;
        R_power = R_power.multiply(R);
    }

    BlasMatrix A_inverted = inverted.multiply(B);
    return A_inverted;
}