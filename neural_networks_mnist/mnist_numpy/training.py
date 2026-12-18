"""Этап 4. Обучение на мини-батчах."""

import numpy as np

from .loss import softmax_cross_entropy


def train_epoch(model, x, labels, batch_size, learning_rate, rng):
    """Перемешивает объекты и проводит один проход по обучающей выборке.

    Для каждого мини-батча считает логиты, потери и градиенты, затем
    обновляет модель. Возвращает среднюю потерю по всем объектам эпохи,
    вычисленную по потерям мини-батчей перед соответствующими обновлениями.
    """
    indices = rng.permutation(len(labels))
    total_loss = 0.0
    for start in range(0, len(labels), batch_size):
        batch = indices[start:start + batch_size]
        logits = model.forward(x[batch])
        loss, d_logits = softmax_cross_entropy(logits, labels[batch])
        model.backward(d_logits)
        model.step(learning_rate)
        # Последний батч может быть короче, поэтому учитываем его размер.
        total_loss += float(loss) * len(batch)
    return total_loss / len(labels)
