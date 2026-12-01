#include <mpi.h>
#include <pthread.h>
#include <stddef.h>
#include <stdio.h>
#include <string.h>
#include <sys/types.h>
#include "../src/bwa.h"
#include "../src/parallel_aux.h"

int main(int argc, char **argv)
{
	const char source[] = "0123456789abcdefghijklmnopqrstuvwxyz";
	const size_t sizes[] = {0, 1, 2, 3, 7, 8, 9, 11, 17, 31};
	const int thread_counts[] = {1, 2, 3, 4, 8};
	MPI_File file;
	int provided, rank, errors = 0, total;
	MPI_Init_thread(&argc, &argv, MPI_THREAD_MULTIPLE, &provided);
	if (provided < MPI_THREAD_MULTIPLE) MPI_Abort(MPI_COMM_WORLD, 1);
	MPI_Comm_rank(MPI_COMM_WORLD, &rank);
	if (argc != 2 || MPI_File_open(MPI_COMM_SELF, argv[1], MPI_MODE_RDONLY,
	                               MPI_INFO_NULL, &file) != MPI_SUCCESS)
		MPI_Abort(MPI_COMM_WORLD, 1);

	for (size_t t = 0; t < sizeof(thread_counts) / sizeof(thread_counts[0]); t++) {
		for (size_t s = 0; s < sizeof(sizes) / sizeof(sizes[0]); s++) {
			char buffer[sizeof(source)];
			pthread_t threads[8];
			struct struct_pread_fastq args[8];
			memset(buffer, '!', sizeof(buffer));
			for (int i = 0; i < thread_counts[t]; i++) {
				args[i].total_thread = thread_counts[t];
				args[i].thread_id = i;
				args[i].offset = 3;
				args[i].size = sizes[s];
				args[i].buffer = buffer;
				args[i].fd = file;
				if (pthread_create(&threads[i], NULL, pread_fastq_chunck, &args[i]) != 0)
					MPI_Abort(MPI_COMM_WORLD, 1);
			}
			for (int i = 0; i < thread_counts[t]; i++)
				if (pthread_join(threads[i], NULL) != 0) MPI_Abort(MPI_COMM_WORLD, 1);
			if (memcmp(buffer, source + 3, sizes[s]) != 0) errors++;
			for (size_t i = sizes[s]; i < sizeof(buffer); i++)
				if (buffer[i] != '!') errors++;
		}
	}
	MPI_File_close(&file);
	MPI_Allreduce(&errors, &total, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
	if (rank == 0) printf("FASTQ read partitions: %d mismatches\n", total);
	MPI_Finalize();
	return total != 0;
}
