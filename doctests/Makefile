CXX = g++
CXXFLAGS = -std=c++17 -Wall -Werror -I./doctest -I..

OBJDIR = obj
SRCS = $(wildcard *.cpp)
OBJS = $(patsubst %.cpp,$(OBJDIR)/%.o,$(SRCS))

TEST_EXEC = test_app
LEGACY_EXEC = $(OBJDIR)/legacy_app
MPI_EXEC = $(OBJDIR)/mpi_app

all: $(TEST_EXEC) $(LEGACY_EXEC) $(MPI_EXEC)

$(TEST_EXEC): $(OBJS)
	$(CXX) $(CXXFLAGS) $^ -o $@

$(OBJDIR)/%.o: %.cpp | $(OBJDIR)
	$(CXX) $(CXXFLAGS) -MMD -MP -c $< -o $@

# TOOFUS_LEGACY_NUMERICS has to be tested in a separate program
$(LEGACY_EXEC): legacy/legacy_test.cpp | $(OBJDIR)
	$(CXX) $(CXXFLAGS) -MMD -MP -MF $@.d $< -o $@

# The same for __MPI. The folder mpi contains a false mpi.h, so MPI is not needed
$(MPI_EXEC): mpi/profiler_mpi_test.cpp | $(OBJDIR)
	$(CXX) $(CXXFLAGS) -Impi -MMD -MP -MF $@.d $< -o $@

$(OBJDIR):
	mkdir -p $(OBJDIR)

run: $(TEST_EXEC) $(LEGACY_EXEC) $(MPI_EXEC)
	./$(TEST_EXEC) -s
	./$(LEGACY_EXEC)
	./$(MPI_EXEC)

clean:
	rm -rf $(OBJDIR) $(TEST_EXEC)

# A test is compiled again when one of the headers it uses has changed
-include $(wildcard $(OBJDIR)/*.d)
