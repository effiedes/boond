CC = g++

CFLAGS = -std=c++17 -Wall -DNDEBUG -DBOOST -DLONGLONG_COST -DLONGDOUBLE_PROB

OFLAGS = -O3

TB2_PATH=./dep/toulbar2

TB2_LIB = -L$(TB2_PATH)/build/lib/Linux
TB2_INCLUDE = -I$(TB2_PATH)/src

SRC_DIR := src
SRC_FILES := $(wildcard $(SRC_DIR)/*.cpp | wildcard $(SRC_DIR)/*.cpp)
OBJ_FILES := $(patsubst $(SRC_DIR)/%.cpp,$(SRC_DIR)/%.o,$(SRC_FILES))

$(SRC_DIR)/%.o: $(SRC_DIR)/%.cpp
	$(CC) $(OFLAGS) $(CFLAGS) $(TB2_INCLUDE) $^ -c -o $@

all: boond

boond: $(OBJ_FILES)
	$(CC) $(OFLAGS) $(CFLAGS) $(TB2_INCLUDE) $^ -o $@ $(TB2_LIB) -ltb2 -lgmp -lboost_graph -lboost_iostreams -lz -llzma -Wl,-rpath=dep/toulbar2/build/lib/Linux

run: boond
	export LD_LIBRARY_PATH=$(TB2_PATH)/build/lib/Linux && ./$^

clean:
	rm $(SRC_DIR)/*.o && rm boond
