CC = g++
CFLAGS = -Wall -Wextra -Wno-unknown-pragmas -O3 -std=c++11

SRCS = tb_kalman.cpp kalman_filter.cpp
HEADERS = kalman_filter.h ap_fixed_mock.h
TARGET = tb_kalman

all: $(TARGET)

$(TARGET): $(SRCS) $(HEADERS)
	$(CC) $(CFLAGS) $(SRCS) -o $(TARGET)

run: $(TARGET)
	./$(TARGET)

clean:
	rm -f $(TARGET)
