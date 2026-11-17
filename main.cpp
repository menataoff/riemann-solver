#include "config.hpp"
#include "output.hpp"
#include "exact_riemann_solver.hpp"
#include "sample_solution.hpp"
#include "face_flux.hpp"
#include "solver_factory.hpp"

#include <exception>
#include <iostream>

// Точка входа в консольную программу. Здесь нет формул точного решателя:
// main связывает чтение YAML, вызовы расчётных функций и печать результата.
// При добавлении сеточной схемы её цикл по ячейкам и времени будет отдельным модулем.
int main(int argc, char* argv[]) {
    try {
        // Первый аргумент командной строки — путь к YAML-файлу. Если аргумент
        // не указан, читаем config.yaml относительно текущего рабочего каталога.
        // load_config также проверяет числовые ограничения и допустимые имена
        // решателя, схемы и граничных условий. Сама задача Римана здесь ещё
        // не решается.
        const Config config = load_config(argc > 1 ? argv[1] : "config.yaml");

        // Output выбирает поток для диагностического текста по output.destination:
        // std::cout для console или открытый output.file для file. При записи
        // в файл его родительский каталог создаётся автоматически. Это не
        // управление CSV и рисунками: их создают отдельные программы.
        Output output(config);
        auto& out = output.get_stream();

        // Печатаем входные данные, чтобы по результату было видно, для какого
        // разрыва выполнен расчёт. initial.left/right — начальные состояния
        // по сторонам x0; boundary.left/right сейчас лишь проверяются парсером.
        // Граничные условия начнут действовать после добавления сетки.
        out << "Riemann problem: x0=" << config.discontinuity
            << ", gamma=" << config.gamma << '\n';
        out << "left: rho=" << config.left.rho << ", u=" << config.left.u
            << ", p=" << config.left.p << '\n';
        out << "right: rho=" << config.right.rho << ", u=" << config.right.u
            << ", p=" << config.right.p << '\n';

        // Прямой вызов, который строит полное решение задачи Римана.
        // solve_riemann реализован в src/exact_riemann_solver.cpp и вызывает
        // проверку вакуума, решение уравнения для p*, расчёт звёздных состояний
        // и скоростей волн. Здесь передаются только два состояния и gamma;
        // координаты, время, сетка и файлы точному решателю не нужны.
        const RiemannResult result = solve_riemann(config.left, config.right, config.gamma);

        // Если исходные скорости приводят к вакууму, численного решения в
        // result.solution нет. Не обращаемся к нему и не пытаемся считать
        // состояние или поток; сообщаем причину и штатно завершаем программу.
        if (result.vacuum.occurs) {
            out << "Vacuum occurs: u_right - u_left=" << result.vacuum.velocity_difference
                << " >= limit=" << result.vacuum.limit << '\n';
            out << "Solution with vacuum is not required for this assignment.\n";
            return 0;
        }

        // После проверки вакуума solution содержит все части точного решения.
        // pressure хранит найденное p*, начальную оценку GUESSP, выбранную
        // ветвь GUESSP и число итераций Ньютона. Печатаем эти данные отдельно,
        // чтобы можно было сверить метод и сходимость с таблицами тестов.
        const RiemannSolution& solution = *result.solution;
        const PressureResult& pressure = solution.pressure;
        out << "p_star=" << pressure.pressure << ", guess=" << pressure.initial_pressure
            << " (" << guess_method_name(pressure.guess_method) << ")"
            << ", Newton iterations=" << pressure.iterations << '\n';

        // Между волнами давление p* и скорость u* одинаковы по обе стороны
        // контактного разрыва, а плотности rho_star_left/right могут различаться.
        const StarState& star = solution.star;
        out << "u_star=" << star.u << ", rho_star_left=" << star.rho_left
            << ", rho_star_right=" << star.rho_right << '\n';

        // Для удара существует одна скорость фронта; для волны разрежения
        // нужны две скорости — головы и хвоста веера. Лямбда только печатает
        // уже вычисленные данные и не определяет тип волны самостоятельно.
        const WavePair& waves = solution.waves;
        auto print_wave = [&out](const char* side, const WaveInfo& wave) {
            out << side << " wave: " << wave_type_name(wave.type);
            if (wave.type == WaveType::Shock) {
                out << ", speed=" << wave.speed;
            } else {
                out << ", head=" << wave.head_speed << ", tail=" << wave.tail_speed;
            }
            out << '\n';
        };
        print_wave("left", waves.left);
        print_wave("right", waves.right);

        // Отбираем точное состояние в выбранной пользователем точке и моменте.
        // Решение самоподобно: ему достаточно луча S = (x - x0) / t. По S
        // sample_solution определяет, лежит ли точка перед волной, за ней
        // или внутри веера разрежения. sample_time уже проверен на t > 0.
        const double s = (config.sample_x - config.discontinuity) / config.sample_time;
        const PrimitiveState sample = sample_solution(s, config.left, config.right,
                                                      config.gamma, star, waves);
        out << "sample at S=" << s << ": rho=" << sample.rho << ", u=" << sample.u
            << ", p=" << sample.p << '\n';

        // Отдельно считаем поток через неподвижную грань исходного разрыва.
        // Для неё S = 0 независимо от output.sample_x и output.sample_time.
        // calculate_face_flux возвращает и W(0), и три компоненты F(W(0)).
        const FaceResult face = calculate_face_flux(config.left, config.right, config.gamma,
                                                    star, waves);

        // Демонстрируем общий интерфейс будущих решателей потока. Сейчас
        // фабрика знает только exact; ExactFluxSolver внутри повторно вызывает
        // solve_riemann и возвращает тот же поток, что есть в face.flux.
        // Это пока не шаг схемы Годунова: сетки и обновления ячеек здесь нет.
        const auto solver = make_solver(config.solver_name);
        const Flux interface_flux = solver->solve_flux(config.left, config.right, config.gamma);

        // Печатаем состояние на грани из прямого вызова и поток из интерфейса.
        // Программа не записывает профили: для них служит export_case.
        out << "face at S=0: rho=" << face.state.rho << ", u=" << face.state.u
            << ", p=" << face.state.p << '\n';
        out << "flux: mass=" << interface_flux.mass << ", momentum=" << interface_flux.momentum
            << ", energy=" << interface_flux.energy << '\n';
        return 0;
    } catch (const std::exception& error) {
        // Ошибки чтения конфигурации, открытия файла вывода и вычислений
        // показываем в stderr. Ненулевой код позволяет скрипту запуска
        // отличить ошибку от успешно выполненного расчёта.
        std::cerr << "Error: " << error.what() << '\n';
        return 1;
    }
}
