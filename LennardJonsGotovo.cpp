#include <iostream>
#include <thread>
#include <chrono>
#include <vector>
#include <random>
#include <cmath>
#include <iomanip>
#include <windows.h> // Для плавной перерисовки без мерцания

using namespace std;

struct particle {
    float x, y, Vx, Vy;
    float ax, ay;
    float maxX, maxY;
    float minX, minY;
    int n; // номер частицы
};

// Параметры запуска программы (в безразмерных единицах Леннарда-Джонса: sigma = 1, eps = 1)
const int N1 = 40;
const int N2 = 80;
const float rad = 0.5f; // половина sigma (sigma = 1)
const float L = 30.0f;
const float H = 20.0f;
const float Lx = L / 2.0f;
const float Ly = 0.0f;
const float dt = 0.005f; // шаг по времени
const int steps = 10000;
const int steps2 = 5000; // шаг, на котором перегородка убирается

// Начальные температуры (дисперсии скоростей)
const float T1 = 1.0f;
const float T2 = 3.0f;

// Перемещение курсора в левый верхний угол консоли без очистки экрана
void setCursorTop() {
    COORD coord = { 0, 0 };
    SetConsoleCursorPosition(GetStdHandle(STD_OUTPUT_HANDLE), coord);
}

// Скрытие мигающего курсора консоли для более чистого вывода
void hideCursor() {
    HANDLE consoleHandle = GetStdHandle(STD_OUTPUT_HANDLE);
    CONSOLE_CURSOR_INFO info;
    info.dwSize = 100;
    info.bVisible = FALSE;
    SetConsoleCursorInfo(consoleHandle, &info);
}

// Функция столкновения частицы со стенками
void bounceWalls(particle& p) {
    // правая стенка
    if (p.x + rad > p.maxX) {
        p.x = p.maxX - rad;
        p.Vx = -p.Vx;
    }
    // левая стенка
    if (p.x - rad < p.minX) {
        p.x = p.minX + rad;
        p.Vx = -p.Vx;
    }
    // верхняя стенка
    if (p.y + rad > p.maxY) {
        p.y = p.maxY - rad;
        p.Vy = -p.Vy;
    }
    // нижняя стенка
    if (p.y - rad < p.minY) {
        p.y = p.minY + rad;
        p.Vy = -p.Vy;
    }
}

// Расчет силы Леннарда-Джонса (sigma = 1, eps = 1)
float forceLJ(float r) {
    if (r > 2.5f) return 0.0f;
    if (r < 0.7f) r = 0.7f; // защита от слишком больших сил при случайном сближении
    float ri = 1.0f / r;
    float ri3 = ri * ri * ri;
    float ri6 = ri3 * ri3;
    float g = 24.0f * ri * ri6 * (2.0f * ri6 - 1.0f);
    return g / r; // возвращает F / r
}

void calcAcceler(vector<particle>& Particles) {
    for (auto& p : Particles) {
        p.ax = 0.0f;
        p.ay = 0.0f;
    }
    for (size_t i = 0; i < Particles.size(); i++) {
        for (size_t j = i + 1; j < Particles.size(); j++) {
            float dx = Particles[i].x - Particles[j].x;
            float dy = Particles[i].y - Particles[j].y;
            float r = sqrt(dx * dx + dy * dy);
            if (r < 2.5f && r > 0.0f) {
                float f = forceLJ(r);
                Particles[i].ax += f * dx;
                Particles[i].ay += f * dy;
                Particles[j].ax -= f * dx;
                Particles[j].ay -= f * dy;
            }
        }
    }
}

// Расчет и вывод температуры и давления в левой, правой частях и во всем объеме
void printStats(const vector<particle>& Particles, int step) {
    float v2_left = 0, v2_right = 0;
    int count_left = 0, count_right = 0;

    for (const auto& p : Particles) {
        float v2 = p.Vx * p.Vx + p.Vy * p.Vy;
        if (p.x < Lx) {
            v2_left += v2;
            count_left++;
        }
        else {
            v2_right += v2;
            count_right++;
        }
    }

    float S_left = Lx * H;
    float S_right = (L - Lx) * H;
    float S_all = L * H;

    // В 2D газе средняя кинетическая энергия на частицу: ke = 0.5 * <v^2> = T
    float temp_left = (count_left > 0) ? (0.5f * v2_left / count_left) : 0.0f;
    float temp_right = (count_right > 0) ? (0.5f * v2_right / count_right) : 0.0f;
    float temp_all = 0.5f * (v2_left + v2_right) / Particles.size();

    // Давление идеального газа P = n * T = (N / S) * T
    float press_left = (count_left / S_left) * temp_left;
    float press_right = (count_right / S_right) * temp_right;
    float press_all = (Particles.size() / S_all) * temp_all;

    cout << fixed << setprecision(3);
    cout << "Step: " << step << "          \n";
    if (step < steps2)
        cout << "Peregorodka: est          \n";
    else
        cout << "Peregorodka: net          \n";

    // Пробелы в конце каждой строки стирают остатки предыдущего вывода
    cout << "Left  -> N = " << setw(3) << count_left << " | T = " << temp_left << " | P = " << press_left << "          \n";
    cout << "Right -> N = " << setw(3) << count_right << " | T = " << temp_right << " | P = " << press_right << "          \n";
    cout << "Total -> N = " << setw(3) << Particles.size() << " | T = " << temp_all << " | P = " << press_all << "          \n";
}

int main() {
    hideCursor();
    system("cls"); // Очищаем экран один раз в самом начале

    mt19937 gen(42);
    normal_distribution<float> dist(0.0f, 1.0f);
    vector<particle> Particles;
    Particles.reserve(N1 + N2);

    auto start = chrono::steady_clock::now();

    // Инициализация частиц в левой части сосуда
    float vxc1 = 0, vyc1 = 0;
    int cols1 = 5;
    float dx1 = (Lx - 2.0f) / cols1;
    float dy1 = (H - 2.0f) / (N1 / cols1);

    for (int i = 0; i < N1; i++) {
        particle p;
        p.n = i;
        p.maxX = Lx;
        p.maxY = H;
        p.minX = 0;
        p.minY = 0;
        p.ax = 0;
        p.ay = 0;
        p.Vx = dist(gen) * sqrt(T1);
        p.Vy = dist(gen) * sqrt(T1);
        vxc1 += p.Vx;
        vyc1 += p.Vy;
        p.x = 1.0f + (i % cols1) * dx1;
        p.y = 1.0f + (i / cols1) * dy1;
        Particles.push_back(p);
    }

    // Обнуляем скорость центра масс левого газа
    vxc1 /= N1;
    vyc1 /= N1;
    for (int i = 0; i < N1; i++) {
        Particles[i].Vx -= vxc1;
        Particles[i].Vy -= vyc1;
    }

    // Инициализация частиц в правой части сосуда
    float vxc2 = 0, vyc2 = 0;
    int cols2 = 8;
    float dx2 = (L - Lx - 2.0f) / cols2;
    float dy2 = (H - 2.0f) / (N2 / cols2);

    for (int i = 0; i < N2; i++) {
        particle p;
        p.n = N1 + i;
        p.maxX = L;
        p.maxY = H;
        p.minX = Lx;
        p.minY = 0;
        p.ax = 0;
        p.ay = 0;
        p.Vx = dist(gen) * sqrt(T2);
        p.Vy = dist(gen) * sqrt(T2);
        vxc2 += p.Vx;
        vyc2 += p.Vy;
        p.x = Lx + 1.0f + (i % cols2) * dx2;
        p.y = 1.0f + (i / cols2) * dy2;
        Particles.push_back(p);
    }

    // Обнуляем скорость центра масс правого газа
    vxc2 /= N2;
    vyc2 /= N2;
    for (int i = N1; i < N1 + N2; i++) {
        Particles[i].Vx -= vxc2;
        Particles[i].Vy -= vyc2;
    }

    // Начальный расчет ускорений
    calcAcceler(Particles);

    // Основной цикл, в котором течет время
    for (int i = 0; i < steps; i++) {
        // Убираем перегородку
        if (i == steps2) {
            for (auto& p : Particles) {
                p.minX = 0;
                p.maxX = L;
            }
        }

        // Скоростной алгоритм Верле
        for (auto& p : Particles) {
            p.x += p.Vx * dt + 0.5f * p.ax * dt * dt;
            p.y += p.Vy * dt + 0.5f * p.ay * dt * dt;
            p.Vx += 0.5f * p.ax * dt;
            p.Vy += 0.5f * p.ay * dt;
            bounceWalls(p);
        }

        calcAcceler(Particles);

        for (auto& p : Particles) {
            p.Vx += 0.5f * p.ax * dt;
            p.Vy += 0.5f * p.ay * dt;
        }

        if (i % 100 == 0) {
            setCursorTop();
            auto now = chrono::steady_clock::now();
            chrono::duration<float> dtime = now - start;
            cout << fixed << setprecision(2) << dtime.count() << " sec          \n";
            printStats(Particles, i);
        }
    }

    return 0;
}
