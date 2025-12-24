#include "matrix.hpp"
#include <iostream>
#include <random>

using namespace std;

//grid(i,j)
//a b c
//d e f
//g h i

//grid[i]
//[ a b c d e f g h i ]


Matrix:: Matrix (int n) : size (n), grid(n*n, 0.0f) {} // ноль типа float

int Matrix:: index(int rows, int columns)//из двумерки в индекс одномерного массива
{
    return rows * size + columns;
}

void Matrix:: fillIdentity()
{
    std::fill(grid.begin(), grid.end(), 0.0f);
    int N = size;
    for (int i = 0; i < N; i ++)
    {
        grid[index(i,i)] = 1.0f; 
    }    
}

void Matrix:: fill()
{
    int N = size;
    random_device rd;
    mt19937_64 rng(rd());
    uniform_real_distribution<> dis(0.0f, 10.f);
    uniform_real_distribution<> dis_diag(10.0f * N, 20.f * N); // если диагональ больше суммы других элементов строки, то матрица будет невырожденной

    for (int i = 0; i < N; i ++)
    {
        for (int j = 0; j < N; j++)
        {
            if (i==j) // диагональ
            {
                grid[index(i,j)] = dis_diag(rng);
            }
            else
            {
                grid[index(i,j)] = dis(rng);
            }
        }
    }
}

void Matrix:: transpose()
{
    int N = size;

    for (int i = 0; i < N; i ++)
    {
        for (int j = i + 1; j < N; j ++)
        {
            swap(grid[index(i,j)], grid[index(j,i)]); 
        }
    }  
}

float Matrix:: findMatrixOneNorm() // максимальная сумма по столбцу
{
    int N = size;
    float result = 0.0f;

    for (int j = 0; j < N; j++)
    {
        float current_sum = 0.0f;
        for (int i = 0; i < N; i++)
        {
            current_sum += std::fabs(grid[index(i,j)]);
        }
        result = std::max(result, current_sum);
    }

    return result;
}

float Matrix:: findMatrixInfNorm() // максимальная сумма по строке
{
    int N = size;
    float result = 0.0f;

    for (int i = 0; i < N; i++)
    {
        float current_sum = 0.0f;
        for (int j = 0; j < N; j++)
        {
            current_sum += std::fabs(grid[index(i,j)]);
        }
        result = std::max(result, current_sum);
    }

    return result;
}


float Matrix::calcDiff(Matrix& other) const
{
    float diff = 0.0f;

    for (int i = 0; i < size * size; ++i)
    {
        diff += std::fabs(grid[i] - other.grid[i]);
    }

    return diff;
}
