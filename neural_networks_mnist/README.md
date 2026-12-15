# Распознавание рукописных цифр на NumPy

Курсовой проект по [заданию CyberAthlet](https://github.com/CyberAthlet/NN_course). Реализация полносвязной сети с одним скрытым слоем и ручным вычислением градиентов. [Отчёт и результаты](REPORT.md).

## Запуск

Откройте терминал в папке `neural_networks_mnist`. Нужны Python 3.10 или новее и доступ к сети для установки NumPy и первой загрузки MNIST. Расчёт выполняется на CPU.

```powershell
python -m pip install -r requirements.txt
python -m unittest discover -v
python -m mnist_numpy.data
python train.py --hidden-size 32 --epochs 15 --run-dir runs/h32
python train.py --hidden-size 64 --epochs 15 --run-dir runs/h64
python train.py --hidden-size 128 --epochs 15 --run-dir runs/h128
python train.py --hidden-size 128 --epochs 15 --test --run-dir runs/test15
```

Последняя команда заново обучает выбранную по валидации сеть. Для повторных запусков задавайте новые имена каталогов. Если зеркало недоступно, поместите четыре архива с [MNIST](https://github.com/cvdfoundation/mnist#download) в `data/mnist/`.

В каждом каталоге запуска появятся `history.csv` и `metrics.json`. Ключ `--test` добавляет `confusion.csv` и `mistakes.csv`. Для просмотра примера выполните `python -m mnist_numpy.data --split test --index 321`.

## Порядок чтения кода

1. [Нейрон, Dense и ReLU](mnist_numpy/layers.py) вычисляют выходы и градиенты.
2. [Функция потерь](mnist_numpy/loss.py) возвращает среднюю ошибку и градиент по логитам.
3. [MLP](mnist_numpy/model.py) соединяет слои и обновляет параметры.
4. [Обучение](mnist_numpy/training.py) обрабатывает одну эпоху. [Сценарий запуска](train.py) загружает данные, повторяет эпохи и сохраняет результаты.
