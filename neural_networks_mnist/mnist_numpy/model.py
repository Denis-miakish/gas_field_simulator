"""Этап 4. Полносвязная сеть с одним скрытым слоем."""

from .layers import Dense, ReLU


class MLP:
    def __init__(self, n_inputs, hidden_size, n_classes, rng):
        """Собирает self.hidden (Dense), self.activation (ReLU) и self.output (Dense)."""
        self.hidden = Dense(n_inputs, hidden_size, rng)
        self.activation = ReLU()
        self.output = Dense(hidden_size, n_classes, rng)

    def forward(self, x):
        """Принимает батч (B, n_inputs) и возвращает логиты (B, n_classes)."""
        z = self.hidden.forward(x)
        a = self.activation.forward(z)
        logits = self.output.forward(a)
        return logits

    def backward(self, d_logits):
        """Передаёт градиент через слои в обратном порядке и возвращает d_x."""
        d_hidden = self.output.backward(d_logits)
        d_hidden = self.activation.backward(d_hidden)
        return self.hidden.backward(d_hidden)

    def step(self, learning_rate):
        """Одним шагом градиентного спуска обновляет веса и смещения обоих слоёв."""
        for layer in (self.hidden, self.output):
            layer.weights -= learning_rate * layer.d_weights
            layer.bias -= learning_rate * layer.d_bias
