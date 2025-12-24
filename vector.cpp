#include "vector.hpp"
#include <xmmintrin.h>

VMatrix::VMatrix(int n) : Matrix(n) {}



//__m128 - 128-битный регистр, хранит 4 float по 32 бита каждый

VMatrix VMatrix::operator+(const VMatrix& other)
{
    VMatrix result(size);
    int nFloats = grid.size();
    int i = 0;

	for (i; i <= nFloats - 4; i += 4) 
    {
        __m128 a = _mm_load_ps(&grid[i]);//указатетель на i-й элем, потом догружает 3 после него
        __m128 b = _mm_load_ps(&other.grid[i]);
         _mm_store_ps(&result.grid[i], _mm_add_ps(a, b)); 
    }
    // хвост
	for (i; i < nFloats; ++i)// если не кратно 4
    {
        result.grid[i] = grid[i] + other.grid[i];
    }
        
    return result;
}

VMatrix& VMatrix::multScalar(float scalar)
{
    int nFloats = grid.size();
	__m128 s = _mm_set1_ps(scalar);
    int i = 0;

    for (i; i <= nFloats - 4; i += 4)
    {
        __m128 a = _mm_load_ps(&grid[i]);
		_mm_store_ps(&grid[i], _mm_mul_ps(a, s));//grid[i..i+3] *= scalar
    }
    // хвост
    for (i; i < nFloats; ++i)
    {
        grid[i] *= scalar;        
    }

    return *this;
}

// Умножение матриц A * B с использованием SSE
VMatrix VMatrix::multiply(const VMatrix& other)
{
    VMatrix result(size);                   // матрица результата C

    // цикл по строкам матрицы A и C
    for (int i = 0; i < size; ++i)
    {
        float* c = &result.grid[index(i, 0)]; // указатель на начало строки C[i]

        // цикл по элементам строки A[i] / строкам B
        for (int k = 0; k < size; ++k)
        {
            float* b = const_cast<float*>(&other.grid[index(k, 0)]);
            // указатель на строку B[k]
            // (const_cast используется, потому что load_ps требует неконстантный указатель)

            float a = grid[index(i, k)];    // элемент A[i][k]
            int j = 0;                      // индекс по строке

            // SIMD-цикл: считаем C[i][j..j+3]
            for (j; j + 3 < size; j += 4)
            {
                __m128 c_vec = _mm_load_ps(c + j); // загружаем 4 элемента C[i][j]
                __m128 b_vec = _mm_load_ps(b + j); // загружаем 4 элемента B[k][j]
                __m128 a_vec = _mm_set1_ps(a);     // broadcast A[i][k]

                // c_vec = c_vec + a * b_vec
                c_vec = _mm_add_ps(c_vec, _mm_mul_ps(a_vec, b_vec));

                _mm_store_ps(c + j, c_vec);        // сохраняем результат в C
            }

            // хвост: если размер строки не кратен 4
            for (j; j < size; ++j)
            {
                c[j] += a * b[j];            // обычная scalar-формула
            }
        }
    }
    return result;
}

VMatrix VMatrix::inverse(VMatrix& A, int M)
{
    VMatrix B = A;
    B.transpose();

    float norm_one = A.findMatrixOneNorm();
    float norm_inf = A.findMatrixInfNorm();
    B.multScalar(1.0f / (norm_one * norm_inf));

    VMatrix I(A.size);
    I.fillIdentity();

    VMatrix R = I + (B.multiply(A)).multScalar(-1.0f); // R = I - BA
    VMatrix inverted = I;

    VMatrix R_power = R;
    for (int k = 1; k < M; k++)
    {
        inverted = inverted + R_power;
        R_power = R_power.multiply(R);
    }

    VMatrix A_inverted = inverted.multiply(B);
    return A_inverted;

}