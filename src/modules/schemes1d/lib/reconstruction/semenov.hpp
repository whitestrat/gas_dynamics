#pragma once
#include "../../../../lib/data_struct.hpp"
#include "minmod.hpp"
#include <cmath>

void slopes_semenov(W w, const Mesh mesh, W result){
    //Первоначальная реконструкция минмодом
    slopes_minmod(w, mesh, result);
    //Проходим и увеличиваем наклоны где это возможно
    for(size_t j = 0; j < 3; j++){
        for(size_t i = 1; i < w.N-3; i++){
            //Экстремумы не трогаем
            //Выбираем минимальный наклон из левого и правого
            if(result[j][i] != 0.0){
                double left = w[j][i-1] + 0.5*result[j][i-1]*(mesh.x[i+1] - mesh.x[i-1]);
                double right = w[j][i+1] - 0.5*result[j][i+1]*(mesh.x[i+1] - mesh.x[i]);
                result[j][i] = (w[j][i] - left, right - w[j][i])/(mesh.x[i+1] - mesh.x[i]);
            }    
        }
    }
}