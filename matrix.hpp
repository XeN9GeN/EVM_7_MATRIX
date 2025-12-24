#pragma once
#include <vector>

class Matrix
{
    public:
        int size;
		alignas(16) std::vector<float> grid; // alignas(16) для векторизации

        explicit Matrix(int n); // explicit не позволяет вызвать метод с неправильным параметром
        int index (int row, int column);
        void fillIdentity(); // единичная матрица
        void fill();
        void transpose();
        float findMatrixOneNorm(); // A_1
        float findMatrixInfNorm(); // A_inf
        float calcDiff(Matrix& other) const;


};
