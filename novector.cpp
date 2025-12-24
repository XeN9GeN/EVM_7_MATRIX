#include "novector.hpp"

NVMatrix::NVMatrix(int n) : Matrix(n) {}

NVMatrix NVMatrix::operator+(const NVMatrix& other)
{
    NVMatrix result(size);

    for (int i = 0; i < grid.size(); ++i)
    {
        result.grid[i] = grid[i] + other.grid[i];
    }

    return result;
}

NVMatrix& NVMatrix::multScalar(float scalar)
{
    for (int i = 0; i < grid.size(); ++i)
    {
        grid[i] *= scalar;        
    }

    return *this;
}

NVMatrix NVMatrix::multiply(const NVMatrix& other)
{
    NVMatrix result(size);                 // матрица результата C

    // i - строка результата, k - строка умножения индекс суммирования (A[i][k] * B[k][j]), j-пстолбец результата, пробегаем строку C[i]
    // цикл по строкам матрицы A и результата C
    for (int i = 0; i < size; ++i)
    {
        // цикл по элементам строки A[i]
        for (int k = 0; k < size; ++k)
        {
            float a = grid[index(i, k)];   // берём элемент A[i][k]

            // добавляем вклад A[i][k] * B[k][j] во всю строку C[i]
            for (int j = 0; j < size; ++j)
            {
                // линейный доступ по памяти:
                // j идёт подряд -> хорошо для кэша и SIMD
                result.grid[index(i, j)] += a * other.grid[index(k, j)];
            }
        }
    }

    return result;                         // возвращаем C = A * B
}
//порядок циклов так, чтобы внутренний цикл шёл по строке, обеспечивая линейный доступ к памяти
// 
// A 1 2   B 5 6          1)1*5 2)1*6  1)2*7 2)2*8 = i=0 19 22
//   3 4     7 8          3)3*5 4)3*6  3)4*7 4)4*8 = i=1 43 50 

//Итерационный метод обращения матрицы через ряд Неймана это способ найти обратную матрицу A^-1 для данной матрицы A
//представляя ее как сумму бесконечного ряда

//A -> B~A^-1 ->   R = I - BA   -> A^-1 = (I + R + R^2 + R^3 + ...)*B
NVMatrix NVMatrix::inverse(NVMatrix& A, int M)
{
    NVMatrix B = A;
    B.transpose();//B=A^T

    float norm_one = A.findMatrixOneNorm();
    float norm_inf = A.findMatrixInfNorm();
	B.multScalar(1.0f / (norm_one * norm_inf));  
    // B = A^T / (||A||_1 * ||A||_inf) — начальное приближение, грубое A^-1
    // Такой выбор гарантирует ||I - BA|| < 1 (сходимость)
    
    NVMatrix I(A.size);
    I.fillIdentity();//единичная

    NVMatrix R = I + (B.multiply(A)).multScalar(-1.0f); // R = I - BA
	// ||R|| < 1, сходимость ряда Неймана гарантирована
    // (BA)^-1 = (I-R)^-1

    NVMatrix inverted = I;//начинаем с I, частичная сумма ряда

	NVMatrix R_power = R;//степень R^k, M - итерации

	//(I-R)^-1 = I + R + R^2 + R^3 + ... + R^(M-1)
    for (int k = 1; k < M; k++) 
    {
        inverted = inverted + R_power;//I + R + R ^ 2 + ... + R ^ (M - 1)
        R_power = R_power.multiply(R);
    }

	//A^-1 = (BA)^-1 * B = (I + R + R^2 + ... + R^(M-1))*B
    NVMatrix A_inverted = inverted.multiply(B);
    return A_inverted;
}