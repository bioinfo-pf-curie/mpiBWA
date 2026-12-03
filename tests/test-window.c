#include <mpi.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
int mpi_chunk_window_create(MPI_Win *, int, MPI_Comm);
int mpi_claim_chunk(MPI_Win, int, uint64_t *);

int main(int argc, char **argv)
{
	int rank, ranks, errors = 0, total = 0;
	uint64_t claims[1000], *all = NULL;
	MPI_Win win;
	MPI_Init(&argc, &argv);
	MPI_Comm_rank(MPI_COMM_WORLD, &rank);
	MPI_Comm_size(MPI_COMM_WORLD, &ranks);
	if (ranks != 4) MPI_Abort(MPI_COMM_WORLD, 1);
	if (mpi_chunk_window_create(&win, 2, MPI_COMM_WORLD) != MPI_SUCCESS) MPI_Abort(MPI_COMM_WORLD, 2);
	for (int i = 0; i < 1000; i++)
		if (mpi_claim_chunk(win, 2, &claims[i]) != MPI_SUCCESS) MPI_Abort(MPI_COMM_WORLD, 3);
	if (rank == 0) all = malloc(4000 * sizeof(*all));
	MPI_Gather(claims, 1000, MPI_UINT64_T, all, 1000, MPI_UINT64_T, 0, MPI_COMM_WORLD);
	if (rank == 0) {
		int seen[4000] = {0};
		for (int i = 0; i < 4000; i++) {
			if (all[i] >= 4000) errors++;
			else seen[all[i]]++;
		}
		for (int i = 0; i < 4000; i++) if (seen[i] != 1) errors++;
		free(all);
		printf("window claims: %d mismatches\n", errors);
	}
	MPI_Allreduce(&errors, &total, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
	MPI_Win_free(&win);
	MPI_Finalize();
	return total != 0;
}
