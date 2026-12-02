/*
This file is part of mpiBWA

The project was developped by Frederic Jarlier from Institut Curie and Nicolas Joly from Institut Pasteur

NGS aligner inspired by BWA-MEM 

Copyright (C) 2016-2021  Institut Curie / Institut Pasteur

You can use, modify and/ or redistribute the software under the terms of license (see the LICENSE file for more details).
   
The software is distributed in the hope that it will be useful, but "AS IS" WITHOUT ANY WARRANTY OF ANY KIND. Users are therefore encouraged to test the software's suitability as regards their requirements in conditions enabling the security of their systems and/or data. 
   
The fact that you are presently reading this means that you have had knowledge of the license and that you accept its terms.

*/


#define _GNU_SOURCE

#ifdef HAVE_CONFIG_H
#include <config.h>
#endif

#ifdef USE_MALLOC_WRAPPERS
#  include "malloc_wrap.h"
#endif

#include <mpi.h>
#include <fcntl.h>
#include <pthread.h>
#include <stdio.h>
#include <zlib.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>
#include <assert.h>
#include <ctype.h>
#include <errno.h>
#include <limits.h>
#include <stdint.h>
#include <sys/stat.h>
#include "utils.h"
#include "fixmate.h"
#include "tokenizer.h"
#include "parallel_aux.h"
#include "bgzf.h"
#include "bgzf.c"

#define DEFAULT_INBUF_SIZE (1024*1024*1024)
#define NB_PROC  "16" //numer of threads for writing
#define CB_NODES "2" //numer of server for writing
#define CB_BLOCK_SIZE  "268435456" /* 256 MBytes - should match FS block size */
#define CB_BUFFER_SIZE  "3758096384" /* multiple of the block size by the number of proc*/
#define DATA_SIEVING_READ "enable"
#define min(a,b) (a>=b?b:a)
#define MAX_CHAR_SIZE 2048

/* MPI_Send/MPI_Recv use int counts, so transfer large arrays in batches. */
static void transfer_read_array(void *buffer, size_t count, size_t element_size,
				MPI_Datatype datatype, int peer, int tag, int send)
{
	size_t offset = 0;
	while (offset < count) {
		int batch = count - offset > INT_MAX ? INT_MAX : (int)(count - offset);
		char *part = (char *)buffer + offset * element_size;
		if (send)
			MPI_Send(part, batch, datatype, peer, tag, MPI_COMM_WORLD);
		else
			MPI_Recv(part, batch, datatype, peer, tag, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
		offset += (size_t)batch;
	}
}

/* Use a fixed-width wire type even when ranks have different size_t types. */
int mpi_transfer_size_t(size_t *buffer, size_t count, int peer, int tag,
                        int send, MPI_Comm comm)
{
	uint64_t wire[1024];
	size_t offset = 0;
	while (offset < count) {
		size_t remaining = count - offset;
		int batch = remaining > 1024 ? 1024 : (int)remaining;
		int i, result;
		if (send) {
			for (i = 0; i < batch; i++) {
				wire[i] = (uint64_t)buffer[offset + i];
				if ((size_t)wire[i] != buffer[offset + i]) {
					fprintf(stderr, "size_t value exceeds uint64_t MPI wire format\n");
					MPI_Abort(comm, 1);
				}
			}
			result = MPI_Send(wire, batch, MPI_UINT64_T, peer, tag, comm);
			if (result != MPI_SUCCESS) return result;
		} else {
			result = MPI_Recv(wire, batch, MPI_UINT64_T, peer, tag, comm, MPI_STATUS_IGNORE);
			if (result != MPI_SUCCESS) return result;
			for (i = 0; i < batch; i++) {
				buffer[offset + i] = (size_t)wire[i];
				if ((uint64_t)buffer[offset + i] != wire[i]) {
					fprintf(stderr, "MPI wire value exceeds local size_t\n");
					MPI_Abort(comm, 1);
				}
			}
		}
		offset += (size_t)batch;
	}
	return MPI_SUCCESS;
}
#define MAX_CHR_NAME_SIZE 200
#define SMALL_STACK (1024*1024)
#define BIG_STACK (1024*1024*512)

int mpi_chunk_window_create(MPI_Win *win, int target, MPI_Comm comm)
{
	uint64_t *base, zero = 0;
	int rank, result;
	result = MPI_Comm_rank(comm, &rank);
	if (result != MPI_SUCCESS) return result;
	result = MPI_Win_allocate(sizeof(uint64_t), sizeof(uint64_t),
	                          MPI_INFO_NULL, comm, &base, win);
	if (result != MPI_SUCCESS) return result;
	if (rank == target) {
		result = MPI_Win_lock(MPI_LOCK_EXCLUSIVE, target, 0, *win);
		if (result != MPI_SUCCESS) return result;
		result = MPI_Put(&zero, 1, MPI_UINT64_T, target, 0, 1, MPI_UINT64_T, *win);
		if (result != MPI_SUCCESS) {
			MPI_Win_unlock(target, *win);
			return result;
		}
		result = MPI_Win_unlock(target, *win);
		if (result != MPI_SUCCESS) return result;
	}
	return MPI_Barrier(comm);
}

int mpi_claim_chunk(MPI_Win win, int target, uint64_t *chunk)
{
	uint64_t increment = 1;
	int result, unlock_result;
	result = MPI_Win_lock(MPI_LOCK_EXCLUSIVE, target, 0, win);
	if (result != MPI_SUCCESS) return result;
	result = MPI_Fetch_and_op(&increment, chunk, MPI_UINT64_T, target, 0, MPI_SUM, win);
	unlock_result = MPI_Win_unlock(target, win);
	return result == MPI_SUCCESS ? unlock_result : result;
}

/* BWA uses a sequence's global ordinal to break alignment ties. */
int64_t *chunk_sequence_offsets(const size_t *first, const size_t *second,
                                size_t count)
{
	uint64_t total = 0;
	int64_t *offsets;
	size_t i;
	if (count > SIZE_MAX / sizeof(*offsets)) {
		fprintf(stderr, "too many chunks for sequence offsets\n");
		MPI_Abort(MPI_COMM_WORLD, 1);
	}
	offsets = malloc((count ? count : 1) * sizeof(*offsets));
	if (!offsets) {
		fprintf(stderr, "cannot allocate chunk sequence offsets\n");
		MPI_Abort(MPI_COMM_WORLD, 1);
	}
	for (i = 0; i < count; i++) {
		offsets[i] = (int64_t)total;
		if ((uintmax_t)first[i] > (uintmax_t)INT64_MAX - total) {
			fprintf(stderr, "chunk sequence count exceeds BWA's int64_t limit\n");
			MPI_Abort(MPI_COMM_WORLD, 1);
		}
		total += (uint64_t)first[i];
		if (second) {
			if ((uintmax_t)second[i] > (uintmax_t)INT64_MAX - total) {
				fprintf(stderr, "chunk sequence count exceeds BWA's int64_t limit\n");
				MPI_Abort(MPI_COMM_WORLD, 1);
			}
			total += (uint64_t)second[i];
		}
	}
	return offsets;
}

int mpi_bcast_size_t(size_t *buffer, size_t count, int root, MPI_Comm comm)
{
	uint64_t wire[1024];
	size_t offset = 0;
	int rank, result;

	result = MPI_Comm_rank(comm, &rank);
	if (result != MPI_SUCCESS) return result;
	do {
		size_t remaining = count - offset;
		int batch = remaining > 1024 ? 1024 : (int)remaining;
		int i;
		if (rank == root) {
			for (i = 0; i < batch; i++) {
				wire[i] = (uint64_t)buffer[offset + i];
				if ((size_t)wire[i] != buffer[offset + i]) {
					fprintf(stderr, "size_t value exceeds uint64_t MPI wire format\n");
					MPI_Abort(comm, 1);
				}
			}
		}
		result = MPI_Bcast(wire, batch, MPI_UINT64_T, root, comm);
		if (result != MPI_SUCCESS) return result;
		if (rank != root) {
			for (i = 0; i < batch; i++) {
				buffer[offset + i] = (size_t)wire[i];
				if ((uint64_t)buffer[offset + i] != wire[i]) {
					fprintf(stderr, "MPI broadcast value exceeds local size_t\n");
					MPI_Abort(comm, 1);
				}
			}
		}
		offset += (size_t)batch;
	} while (offset < count);
	return MPI_SUCCESS;
}

int mpi_allgather_size_t(const size_t *sendbuf, int count, size_t *recvbuf,
                         MPI_Comm comm)
{
	int ranks, result;
	size_t i, total;
	uint64_t *send_wire, *recv_wire;

	result = MPI_Comm_size(comm, &ranks);
	if (result != MPI_SUCCESS) return result;
	if (count < 0 || (count != 0 && (size_t)ranks > SIZE_MAX / (size_t)count)) {
		fprintf(stderr, "invalid size_t all-gather count\n");
		MPI_Abort(comm, 1);
	}
	total = (size_t)ranks * (size_t)count;
	if (total > SIZE_MAX / sizeof(uint64_t)) {
		fprintf(stderr, "size_t all-gather buffer is too large\n");
		MPI_Abort(comm, 1);
	}
	/* Allocate at least one element for MPI implementations requiring buffers. */
	send_wire = malloc((count ? (size_t)count : 1) * sizeof(*send_wire));
	recv_wire = malloc((total ? total : 1) * sizeof(*recv_wire));
	if (!send_wire || !recv_wire) {
		fprintf(stderr, "cannot allocate size_t all-gather buffers\n");
		MPI_Abort(comm, 1);
	}
	for (i = 0; i < (size_t)count; i++) {
		send_wire[i] = (uint64_t)sendbuf[i];
		if ((size_t)send_wire[i] != sendbuf[i]) {
			fprintf(stderr, "size_t value exceeds uint64_t MPI wire format\n");
			MPI_Abort(comm, 1);
		}
	}
	result = MPI_Allgather(send_wire, count, MPI_UINT64_T,
	                       recv_wire, count, MPI_UINT64_T, comm);
	if (result == MPI_SUCCESS) {
		for (i = 0; i < total; i++) {
			recvbuf[i] = (size_t)recv_wire[i];
			if ((uint64_t)recvbuf[i] != recv_wire[i]) {
				fprintf(stderr, "MPI wire value exceeds local size_t\n");
				MPI_Abort(comm, 1);
			}
		}
	}
	free(send_wire);
	free(recv_wire);
	return result;
}

/* Gather the scalar contributions so unsigned overflow cannot be hidden by MPI_SUM. */
int mpi_sum_size_t(const size_t *sendbuf, size_t *recvbuf, int root,
                   int all_ranks, MPI_Comm comm)
{
	int ranks, rank, result, i;
	uint64_t sum = 0, wire = (uint64_t)*sendbuf;
	uint64_t *values = NULL;

	result = MPI_Comm_size(comm, &ranks);
	if (result != MPI_SUCCESS) return result;
	result = MPI_Comm_rank(comm, &rank);
	if (result != MPI_SUCCESS) return result;
	if ((size_t)wire != *sendbuf) {
		fprintf(stderr, "size_t value exceeds uint64_t MPI wire format\n");
		MPI_Abort(comm, 1);
	}
	if (all_ranks || rank == root) {
		if ((size_t)ranks > SIZE_MAX / sizeof(*values)) {
			fprintf(stderr, "size_t reduction buffer is too large\n");
			MPI_Abort(comm, 1);
		}
		values = malloc((size_t)ranks * sizeof(*values));
		if (!values) {
			fprintf(stderr, "cannot allocate size_t reduction buffer\n");
			MPI_Abort(comm, 1);
		}
	}
	if (all_ranks)
		result = MPI_Allgather(&wire, 1, MPI_UINT64_T, values, 1, MPI_UINT64_T, comm);
	else
		result = MPI_Gather(&wire, 1, MPI_UINT64_T, values, 1, MPI_UINT64_T, root, comm);
	if (result == MPI_SUCCESS && (all_ranks || rank == root)) {
		for (i = 0; i < ranks; i++) {
			uint64_t value = values[i];
			if (value > UINT64_MAX - sum) {
				fprintf(stderr, "size_t MPI reduction exceeds uint64_t\n");
				MPI_Abort(comm, 1);
			}
			sum += value;
		}
		*recvbuf = (size_t)sum;
		if ((uint64_t)*recvbuf != sum) {
			fprintf(stderr, "size_t MPI reduction exceeds local size_t\n");
			MPI_Abort(comm, 1);
		}
	}
	free(values);
	return result;
}

#ifdef TIMING
#define xfprintf fprintf
#else
#define xfprintf(...) /**/
#endif
/*
int request_counter = 0;
pthread_mutex_t lock;
size_t total_buffer_to_write_per_rank = 0;
size_t total_buffer_written_per_rank = 0;
int alignment_finish = 0;
struct queue_root *queue;
*/

void init_queue(struct queue_root* queue){
    queue->head = queue->tail = NULL;
    queue->size = 0;
    queue->total_to_wrt = 0;
}

void push_queue(struct queue_root* queue, char *contents){
    struct queue_item *item = malloc(sizeof(struct queue_item));
    item->contents = malloc(strlen(contents)+1);
    item->contents[strlen(contents)]=0;
    memcpy(item->contents, contents, strlen(contents));
    queue->total_to_wrt += strlen(contents); 
    free(contents);
    item->next = NULL;
    if (queue->head == NULL){
        queue->head = queue->tail = item;
    } else {
        queue->tail = queue->tail->next = item;
    }
     queue->size++;
}

int size_queue(struct queue_root* queue){ return queue->size;}
size_t size_to_write_queue(struct queue_root* queue){ return queue->total_to_wrt;}

char *pop_queue(struct queue_root* queue){
    char *popped;
    if (queue->head == NULL){
        return NULL; // causes a compile warning.  Just check for ==NULL when popping.
    } else {
        popped = queue->head->contents;
        struct queue_item* next = queue->head->next;
        free(queue->head);
        queue->head = next;
        if (queue->head == NULL)
            queue->tail = NULL;
    }
    queue->size--;
    queue->total_to_wrt = queue->total_to_wrt - strlen(popped);
    return popped;
}


void init_goff(size_t *goff, MPI_File mpi_filed, size_t fsize,int numproc){


	char * current_line = NULL;
	MPI_Status status;
	int i = 0;
	int j = 0;
	// TODO problem here when we have only one job!
	size_t lsize = fsize/numproc;
	goff[0]=0;
	for(i=1;i<numproc;i++){goff[i]=lsize*i;}
	goff[numproc]=fsize;
	for(i=1;i<numproc;i++){
		current_line =(char*)calloc(2000,sizeof(char));
		//we read 2K caracters
		MPI_File_read_at(mpi_filed, (MPI_Offset)goff[i], current_line, 2000, MPI_CHAR, &status);
		j=0;
		while (j < 2000 ){
			//we check the \n after and before
			j++;
			if (current_line[j] == '+' && current_line[j-1] == '\n') {j++;break;}}
		//then we look for return after quality
		while( j < 2000){j++;if (current_line[j] == '\n') {break;}}
		goff[i]+=(j+1); free(current_line);}

	return;
}

void *find_reads_number_mt(void *thread_arg){

    	#define _read_token_ret(_p) (_p); do { char *tab = strchr((_p), '\n'); if (!tab) goto err_ret;  (_p) = tab + 1; } while (0)
    	struct struct_data_thread_1 *my_data;
    	my_data = (struct struct_data_thread_1 *) thread_arg;

    	size_t offset_in_file           = my_data->offset_in_file_mt;
    	size_t siz2read                 = my_data->size2read_mt;
    	char   *file_to_read            = my_data->file_r1_mt;
    	size_t *p_local_num_reads       = my_data->local_num_reads_mt;
    	size_t *p_total_num_reads       = my_data->total_num_reads_mt;

    	MPI_File  mpi_fd;
    	MPI_Status status;
    	int count;
    	//int fd;
    	int res;
    	res = MPI_File_open(MPI_COMM_SELF, file_to_read, MPI_MODE_RDONLY, MPI_INFO_NULL, &mpi_fd);
    	assert(res==MPI_SUCCESS);
	char *b, *r, *e, *p;
    	size_t offset_end_buff;
    	size_t lines = 0;
    	size_t total_parsing = 0;

    	
    	//preallocation
    	char *buffer_r = malloc(DEFAULT_INBUF_SIZE + 1);
    	assert( buffer_r != NULL );
    	buffer_r[DEFAULT_INBUF_SIZE] = '0';


    	*p_total_num_reads = 0;
    	size_t read_buffer_sz = 0;
    	if ( siz2read < DEFAULT_INBUF_SIZE ) read_buffer_sz = siz2read;
    	else read_buffer_sz = DEFAULT_INBUF_SIZE;
	
	while (1){

		//bef = MPI_Wtime();
        	res = MPI_File_read_at(mpi_fd, (MPI_Offset)offset_in_file, buffer_r, read_buffer_sz, MPI_CHAR, &status);
        	assert(res == MPI_SUCCESS);
        	res = MPI_Get_count(&status, MPI_CHAR, &count);
        	assert(res == MPI_SUCCESS);
        	assert(*buffer_r == '@');
		//aft = MPI_Wtime();
        	//fprintf(stderr, "%s: rank %d thread %d time to read a chunck %f\n", __func__, rank_num, thread_num, aft - bef);

		//bef = MPI_Wtime();
		b = buffer_r;
        	r = b + read_buffer_sz;

        	if ( read_buffer_sz == DEFAULT_INBUF_SIZE){
            		while (r-- != b){if (*r == '\n' && *(r+1) == '+') {r--; break;}}
            		while (r-- != b){if (*r == '\n') break;}
            		while (r-- != b){if (*r == '@') break;}
            		r--;
            		offset_end_buff = (r - b);
        	}
        	else
            		offset_end_buff = (r - b);

        	e = buffer_r + offset_end_buff;
        	lines = 0;
        	p = buffer_r;

        	while (p < e) { (void)_read_token_ret(p); lines++; }

        	*p_local_num_reads =  (lines/4);
        	*p_total_num_reads += *p_local_num_reads;


        	total_parsing   += offset_end_buff;
        	if (total_parsing == siz2read) { break;}
        	if ((siz2read - total_parsing) < DEFAULT_INBUF_SIZE)
            		read_buffer_sz = siz2read - total_parsing;
        	else read_buffer_sz = DEFAULT_INBUF_SIZE;

        	offset_in_file  += offset_end_buff + 1;
		//aft = MPI_Wtime();
                //fprintf(stderr, "%s: rank %d thread %d time to analyze a chunck %f\n", __func__, rank_num, thread_num, aft - bef);
    	}

    	free(buffer_r);
    	assert(total_parsing == siz2read);
    	MPI_File_close(&mpi_fd);

	return (void *)0;

	err_ret:
      		return (void *)-2;

}





///Function used to find the starting reading offset in a given file according to the number of processes used.
//Parameters (ordered):	pointer on the vector that will save these offsets
//			the size of the given file
//			the studied file
//			the number or processes used
//			the rank of the actual process
//quick workflow : 	find the size to read per process
//			define the starting offset arbitrarily
//			browse a sample, from that offset, find the next beginning of a new read
//			update the starting offset in the vector
void find_process_starting_offset_mt(size_t *goff, size_t size, char* file_to_read, int proc_num, int rank_num, int nthreads)
{
	///MPI related resources
	int res; //used to assert success of MPI communications
	MPI_File mpi_fd = NULL; // file descriptor used to open and read from the right file
	MPI_Status status;
	int bytes_read;
	res = MPI_File_open(MPI_COMM_WORLD, file_to_read,  MPI_MODE_RDONLY , MPI_INFO_NULL, &mpi_fd); //open the wanted file
	assert(res==MPI_SUCCESS);
	
	///other resources
	off_t tmp_sz = 1024; //size of the sample from the file, big enough to contain a full read
    	char *buffer_r0 = malloc( tmp_sz + 1); //buffer used to save the sample
	assert(buffer_r0);
	buffer_r0[tmp_sz] = '\0'; 
	size_t lsize = size/(proc_num * nthreads); //proportion of the file 1 process should read
	int i; //used as an iterator
    	char *p, *e, *q; //pointers on the buffer ot find the start of a read
	
	///define the arbitrary offsets
	goff[0]=0;
	for(i = 1 ; i < (proc_num * nthreads) ; i++){ goff[i] = lsize*i;}
    	goff[proc_num * nthreads] = size;

	int k = 0;
    	size_t first_index = rank_num * nthreads;

    	while ( k < nthreads){

      		res = MPI_File_read_at(mpi_fd,  (MPI_Offset)goff[first_index + k], buffer_r0, tmp_sz, MPI_CHAR, &status);
    		assert(res == MPI_SUCCESS);
		res = MPI_Get_count(&status, MPI_CHAR, &bytes_read);
		assert(res == MPI_SUCCESS);
		p = buffer_r0;
		q = buffer_r0;
    		e = buffer_r0 + bytes_read;

		/*
		while (p++ != e){if (*p == '\n' && *(p+1) == '+' && *(p+2) == '\n') {p++; break;}}
            	p++;
            	while (p++ != e){if (*p == '\n') break;}
            	p++;
   		assert(*p == '@');

        	//we update begining offsets with the found value
        	goff[first_index + k] += p - buffer_r0;        
		    memset( buffer_r0, 0, tmp_sz * sizeof(char));
        	k++;
		*/
		while (p < e) {
			if (*p != '@') { p++; continue; }
			if (p != buffer_r0 && *(p-1) != '\n') { p++; continue; }
			q = p + 1;
			while (q < e && *q != '\n') q++;
			if (q == e) break;
			q++;
			while (q < e && *q != '\n') q++;
			if (q == e) break;
			q++;
			if (q < e && *q == '+') break;
			p++;
		}

		if (p == e || q == e) {
			fprintf(stderr, "Could not find a FASTQ record boundary within %ld bytes at offset %zu in %s\n",
				(long)tmp_sz, goff[first_index + k], file_to_read);
			MPI_Abort(MPI_COMM_WORLD, 1);
			return;
		}
                //we update begining offsets with the found value
                goff[first_index + k] += p - buffer_r0;
                memset( buffer_r0, 0, tmp_sz * sizeof(char));
                k++;
	}
	//fprintf(stderr, "finish finding offset rank =%d \n", rank_num);
    ///free the resources no longer needed
    goff[0] = 0;
    free(buffer_r0);
    res = MPI_File_close(&mpi_fd);
    assert(res == MPI_SUCCESS);

}
void *find_reads_size_and_offsets_mt(void *thread_arg){

	#define _read_token_ret(_p) (_p); do { char *tab = strchr((_p), '\n'); if (!tab) goto err_ret; (_p) = tab + 1; } while (0)

    	struct struct_data_thread_2 *my_data;
    	my_data = (struct struct_data_thread_2 *) thread_arg;

    	size_t offset_in_file           = my_data->offset_in_file_mt;
    	size_t siz2read                 = my_data->size2read_mt;
    	char   *file_to_read            = my_data->file_r1_mt;
    	size_t *local_read_offsets      = my_data->local_read_offsets;
    	int    *local_read_size         = my_data->local_read_size;
    	size_t *local_read_bytes        = my_data->local_read_bytes;

    	MPI_File  mpi_fd;
    	MPI_Status status;
    	int count;
    	//int fd;
    	int res;
    	res = MPI_File_open(MPI_COMM_SELF, file_to_read, MPI_MODE_RDONLY, MPI_INFO_NULL, &mpi_fd);
    	assert(res==MPI_SUCCESS);
    	//fd = open(file_to_read, O_RDONLY);


    	//char *buffer_r;
    	char *b, *r, *e, *p, *q, *start_read_p, *end_read_p;
    	size_t offset_end_buff;
    	size_t pos_in_vect =  my_data->previous_read_num;
    	size_t total_parsing = 0;
    	size_t g=0;
    	//preallocation
    	char *buffer_r = malloc(DEFAULT_INBUF_SIZE + 1);
    	assert( buffer_r != NULL );
    	buffer_r[DEFAULT_INBUF_SIZE] = '0';
    	size_t read_buffer_sz = 0;
    	if ( siz2read < DEFAULT_INBUF_SIZE ) read_buffer_sz = siz2read;
    	else read_buffer_sz = DEFAULT_INBUF_SIZE;

	assert(local_read_offsets);
    	assert(local_read_size);
    	assert(local_read_bytes);

    	while (1){


        	//bef = MPI_Wtime();

        	res = MPI_File_read_at(mpi_fd, (MPI_Offset)offset_in_file, buffer_r, read_buffer_sz, MPI_CHAR, &status);
        	assert(res == MPI_SUCCESS);
        	res = MPI_Get_count(&status, MPI_CHAR, &count);
        	assert(res == MPI_SUCCESS);
        	assert(*buffer_r == '@');

       		/*       
        	aft = MPI_Wtime();
        	if (rank_num == 0 && thread_num == 0)
                	fprintf(stderr, "%s: rank %d thread %d time to read a chunck  = %f\n", __func__, rank_num, thread_num, aft - bef);
        	*/

        	b = buffer_r;
        	r = b + read_buffer_sz;

        	if ( read_buffer_sz == DEFAULT_INBUF_SIZE){
            		while (r-- != b){if (*r == '\n' && *(r+1) == '+') {r--; break;}}
            		while (r-- != b){if (*r == '\n') break;}
            		while (r-- != b){if (*r == '@') break;}
            		r--;
            		offset_end_buff = (r - b);
        	}
        	else
            		offset_end_buff = (r - b);

        	p =  buffer_r;
        	q =  buffer_r;
        	e = buffer_r + offset_end_buff;
        	int size=0;
        	g = offset_in_file;

		while (p < e){

            		//qname
            		start_read_p = p;

            		q = _read_token_ret(p);
            		q = p;
            		//read
            		q = _read_token_ret(p);
            		size = p - q - 1;
            		q = p;
            		//+
            		q = _read_token_ret(p);
            		q = p;
            		//qual
            		q = _read_token_ret(p);
            		q = p;
            		end_read_p = p;

            		(local_read_offsets)[pos_in_vect]  = g;
            		(local_read_bytes)[pos_in_vect]    = (end_read_p - start_read_p);
            		assert((local_read_bytes)[pos_in_vect] != 0);
            		(local_read_size)[pos_in_vect]     = size;
            		assert((local_read_size)[pos_in_vect] != 0);

            		size = 0;
            		pos_in_vect++;
            		g += (end_read_p - start_read_p);
            		//t++;g++;

        	}

        	total_parsing   += offset_end_buff;
		if (total_parsing == siz2read) { break;}
        	if ((siz2read - total_parsing) < DEFAULT_INBUF_SIZE)
            		read_buffer_sz = siz2read - total_parsing;
        	else read_buffer_sz = DEFAULT_INBUF_SIZE;

        	offset_in_file  += offset_end_buff + 1;
    	}

	free(buffer_r);
    	assert(total_parsing == siz2read);
    	MPI_File_close(&mpi_fd);
    	
	return (void *)0;

	err_ret:
		return (void *)-2;
}
/*
 *
 * LEFT FOR BACKUP 
 * BUT 
void *find_reads_size_and_offsets_mt(void *thread_arg){


    struct struct_data_thread_1 *my_data;
    my_data = (struct struct_data_thread_1 *) thread_arg;

    size_t offset_in_file           = my_data->offset_in_file_mt;
    size_t siz2read                 = my_data->size2read_mt;
    char   *file_to_read            = my_data->file_r1_mt;
    size_t *p_local_num_reads       = my_data->local_num_reads_mt;
    size_t *p_total_num_reads       = my_data->total_num_reads_mt;
    size_t **local_read_offsets     = my_data->local_read_offsets_mt;
    int    **local_read_size        = my_data->local_read_size_mt;
    size_t **local_read_bytes       = my_data->local_read_bytes_mt;
    //int    rank_num                 = my_data->rank_num_mt;
    //int    thread_num               = my_data->thread_num_mt;


    	
    //begin = MPI_Wtime();
    
    //MPI_File  mpi_fd = NULL;
    int fd;
    //int res;
    //res = MPI_File_open(MPI_COMM_WORLD, file_to_read, MPI_MODE_RDONLY, MPI_INFO_NULL, &mpi_fd);
    //assert(res==MPI_SUCCESS);
    fd = open(file_to_read, O_RDONLY);
    //fprintf(stderr, "in find_reads_size_and_offsets_mt rank %d thread %d step 1 :::: offset_in_file = %zu ::: siz2read = %zu \n", rank_num, thread_num, offset_in_file, siz2read);

    char *b, *r, *t, *e;
    size_t offset_end_buff;
    size_t pos_in_vect = 0;
    size_t lines = 0;
    size_t total_parsing = 0;
    size_t g=0;

    *p_total_num_reads = 0;
    size_t read_buffer_sz = 0;
    size_t new_read_buffer_sz = 0;

    if ( siz2read < DEFAULT_INBUF_SIZE ) read_buffer_sz = siz2read;
    else read_buffer_sz = DEFAULT_INBUF_SIZE;

    char *buffer_r = calloc((read_buffer_sz + 1),sizeof(char));
    assert( buffer_r != NULL );
    buffer_r[read_buffer_sz] = '\0';

    new_read_buffer_sz = read_buffer_sz;

     while (1){

        if (new_read_buffer_sz != read_buffer_sz){
                read_buffer_sz = new_read_buffer_sz;
    		buffer_r[read_buffer_sz] = '\0';
        }
	
        pread(fd, buffer_r, read_buffer_sz, offset_in_file);

	//fprintf(stderr, "in find_reads_size_and_offsets_mt rank %d thread %d after pread \n", rank_num, thread_num);
	assert(*buffer_r == '@');

        b = buffer_r;
        r = b + read_buffer_sz;

        if ( read_buffer_sz == DEFAULT_INBUF_SIZE){
            while (r-- != b){if (*r == '\n' && *(r+1) == '+') {r--; break;}}
            while (r-- != b){if (*r == '\n') break;}
            while (r-- != b){if (*r == '@') break;}
            r--;
            offset_end_buff = (r - b);
        }
        else
            offset_end_buff = (r - b);

	t = buffer_r ;
        e = buffer_r + offset_end_buff;
	//end =  MPI_Wtime();;
	
	//fprintf(stderr, "in find_reads_size_and_offsets_mt rank %d thread %d reading part time %.02f \n", rank_num, thread_num, end-begin);


	//begin = MPI_Wtime();
        lines = 0;
        while (t++ < e){if (*t == '\n') lines++;}
	//fprintf(stderr, "in find_reads_size_and_offsets_mt rank %d thread %d lines = %zu \n", rank_num, thread_num, lines);

        *p_local_num_reads =  (lines/4);
        *p_total_num_reads += *p_local_num_reads;
        *local_read_size    = (int *)realloc(*local_read_size, sizeof(int) * (*p_total_num_reads));
        *local_read_offsets = (size_t *)realloc(*local_read_offsets, sizeof(size_t) * (*p_total_num_reads));
        *local_read_bytes   = (size_t *)realloc(*local_read_bytes, sizeof(size_t) * (*p_total_num_reads));

        assert( *local_read_offsets != NULL);
        assert( *local_read_size    != NULL);
        assert( *local_read_bytes   != NULL);

        t = buffer_r;

        int size=0;

        
        size_t lines3 = 0;

        t = buffer_r;
        
        size_t start_read_offset = 0;

        g = offset_in_file;

 	while (t < e){

            if (lines3 == lines) break;
            assert( *t == '@');

            start_read_offset = g;
            while (*t != '\n'){ t++; g++;}
            t++;g++; lines3++;
            while (*t != '\n' ){ size++; t++; g++;}
            t++;g++; lines3++;
            while (*t != '\n' ){ t++; g++;}
            t++;g++; lines3++;
            while (*t != '\n' ){ t++; g++;}
            lines3++;

            (*local_read_offsets)[pos_in_vect]  = start_read_offset;
            (*local_read_bytes)[pos_in_vect]    = (g - start_read_offset) + 1;
            assert((*local_read_bytes)[pos_in_vect] != 0);
            (*local_read_size)[pos_in_vect]     = size;
            assert((*local_read_size)[pos_in_vect] != 0);

            size = 0;
	    pos_in_vect++;
            t++;g++;

        }
	//fprintf(stderr, "in find_reads_size_and_offsets_mt rank %d thread %d lines = %zu :: lines3 = %zu \n", rank_num, thread_num, lines, lines3);
        assert( lines == lines3 );
        total_parsing   += offset_end_buff;
	//end =  MPI_Wtime();
	
	//fprintf(stderr, "in find_reads_size_and_offsets_mt rank %d thread %d analyse part time %.02f \n", rank_num, thread_num, end-begin);
        if (total_parsing == siz2read) {free(buffer_r); break;}
        if ((siz2read - total_parsing) < DEFAULT_INBUF_SIZE)
            new_read_buffer_sz = siz2read - total_parsing;
        else new_read_buffer_sz = DEFAULT_INBUF_SIZE;

        offset_in_file  += offset_end_buff + 1;
        
    }

    assert(total_parsing == siz2read);
    //fprintf(stderr, "finish find_reads_size_and_offsets_mt rank %d thread %d step 1 \n", rank_num, thread_num);
    //MPI_File_close(&mpi_fd);
    close(fd);
    return 0;
}


void *copy_local_read_info_mt(void *thread_arg){
	struct struct_data_thread_1 *my_data;
    	my_data = (struct struct_data_thread_1 *) thread_arg;
        size_t *p_total_num_reads       = my_data->total_num_reads_mt;
        size_t **local_read_offsets     = my_data->local_read_offsets_mt;
        int    **local_read_size        = my_data->local_read_size_mt;
        size_t **local_read_bytes       = my_data->local_read_bytes_mt;
    
        //fprintf(stderr, "in copy_local_read_info_mt rank %d thread %d step 1 \n", rank_num, thread_num);   
        size_t offset = my_data->previous_read_num;
    	int *p      = my_data->local_read_size + offset;
    	memmove(p, *local_read_size, *p_total_num_reads * sizeof(int));

    	size_t *p1  = my_data->local_read_offsets + offset;
    	memmove(p1, *local_read_offsets, *p_total_num_reads * sizeof(size_t));

    	size_t *p2  = my_data->local_read_bytes + offset;
    	memmove(p2, *local_read_bytes, *p_total_num_reads * sizeof(size_t));
	//fprintf(stderr, "finish copy_local_read_info_mt rank %d thread %d step 1 \n", rank_num, thread_num);
	return 0;	
}
*/






///Function used to find the size and starting offset of each read in a given file
//Parameters (ordered):	the starting offset of the running process
//			the size of the file the process has to read
//			the given file
//			a pointer on the number of reads in the studied interval
//			a pointer on the number of reads in the file
//			a doubly differenciated pointer on the array used to store the offsets
//			a doubly differenciated pointer on the array used to store the sizes
//			the number of processes used
//			the rank of the running process
//quick worflow : 	read from the starting offset 1Go at a time
//			find the last read in that buffer and stop at its end
//			find the number of lines in contains and use it to realloc the size and offset vector
//			then browse the buffer to find the size and starting offset of each read
//			display stats about the time it took to do all the previous actions
void find_reads_size_and_offsets(size_t offset_in_file,
								size_t siz2read,
								char *file_to_read,
								size_t *p_local_num_reads,
								size_t *p_total_num_reads,
								size_t **local_read_offsets,
								int **local_read_size,
								size_t **local_read_bytes){
	
	///MPI related resources
	MPI_File  mpi_fd; //file handle for the given file
	int res; 
	res = MPI_File_open(MPI_COMM_WORLD, file_to_read, MPI_MODE_RDONLY, MPI_INFO_NULL, &mpi_fd);
	assert(res==MPI_SUCCESS);
	
	///Non MPI related resources
	char *buffer_r;
	char *b, *r, *t, *e; //used as iterators
	size_t offset_end_buff;
	size_t pos_in_vect = 0;
	size_t lines = 0;
	size_t total_parsing = 0;
	size_t g=0;
	size_t chunck_count =0;
        size_t chunck_number = 0;
        size_t i1 = 0;
        size_t i2 = 0;

	//init p_total_num_reads
	*p_total_num_reads = 0;
	//you can only read a certain size of file at a time iot reduce the processor load
	size_t read_buffer_sz = 0;
        if ( siz2read < DEFAULT_INBUF_SIZE ) {chunck_number = 1; read_buffer_sz = siz2read;}
        else {
                i1 = siz2read / (size_t)DEFAULT_INBUF_SIZE;
                i2 = siz2read % (size_t)DEFAULT_INBUF_SIZE;
                chunck_number = i1;
                if (i2 != 0) chunck_number++;
                read_buffer_sz = DEFAULT_INBUF_SIZE;
        }
	
	while (chunck_count < chunck_number){

		buffer_r = malloc(read_buffer_sz + 1);
		assert( buffer_r != NULL );
		buffer_r[read_buffer_sz] = '0';
		
		// FOR TEST //
		// MPI_Type_contiguous(read_buffer_sz, MPI_CHAR, &arraytype0);
		// MPI_Type_commit(&arraytype0);
		// MPI_File_set_view(mpi_fd_in2, (MPI_Offset)off_in_file, MPI_CHAR, MPI_CHAR, "native", MPI_INFO_NULL ) ; 
		// res = MPI_File_read(mpi_fd_in2, b , 1, arraytype0, &status);
		res = MPI_File_read_at(mpi_fd, (MPI_Offset)offset_in_file, buffer_r, read_buffer_sz, MPI_CHAR, MPI_STATUS_IGNORE);
		assert(res == MPI_SUCCESS);
		assert(*buffer_r == '@');	

		//we search the last read 
		b = buffer_r;
		r = b + read_buffer_sz;

		if ( read_buffer_sz == DEFAULT_INBUF_SIZE){
			r--;
			//go to last previous read
			while (r != (b+1)){if (*r == '+' && *(r-1) == '\n') break; else r--;}
            		while (r != b){if (*r == '\n') break; else r--;}
            		while (r != b){if (*r == '@') break; else r--;}
            		r--; //stop at \n
            		offset_end_buff = (r - b);
		}
		else
			offset_end_buff = (r - b);

		//we count the number of lines
		t = buffer_r ;
		e = buffer_r + offset_end_buff;
		lines = 0;		
		while (t++ < e){if (*t == '\n') lines++;}

		assert( lines%4 == 0);

		*p_local_num_reads =  (lines/4);
		*p_total_num_reads += *p_local_num_reads;
		//realloc the vectors according to the new number of reads you have
		//they are doubly differenciated because the realloc can change the vector pointer
		*local_read_size  	= (int *)realloc(*local_read_size, sizeof(int) * (*p_total_num_reads));
		*local_read_offsets	= (size_t *)realloc(*local_read_offsets, sizeof(size_t) * (*p_total_num_reads));
		*local_read_bytes	= (size_t *)realloc(*local_read_bytes, sizeof(size_t) * (*p_total_num_reads));

		assert( *local_read_offsets != NULL);
		assert( *local_read_size 	!= NULL);
		assert( *local_read_bytes 	!= NULL);
		
		//for the first first read
		t = buffer_r;
		
		int size=0;
		size_t lines3 = 0;

		t = buffer_r;
		//we move to the next line because we test *(t-1)
		size_t start_read_offset = 0;

		g = offset_in_file;
		//here we browse the buffer and each time we reach a new read we save:
		//- the size of the previous one
		//- the offset of the next one
		//the last_size resource is used in case we're treating the last read

		while (t < e){

			if (lines3 == lines) break;
			assert( *t == '@');

			//we get the read start offset
			start_read_offset = g;
			while (*t != '\n'){ t++; g++;} //the name
			t++;g++; lines3++;
			while (*t != '\n'){ size++; t++; g++;} //the read
			t++;g++; lines3++;//skip \n
			while (*t != '\n'){ t++; g++;} //the +
			t++;g++; lines3++;
			while (*t != '\n'){ t++; g++;} //the qual
			lines3++;

			(*local_read_offsets)[pos_in_vect]	= start_read_offset;
			(*local_read_bytes)[pos_in_vect]	= (g - start_read_offset) + 1;
			assert((*local_read_bytes)[pos_in_vect] != 0);
			(*local_read_size)[pos_in_vect] 	= size;
			assert((*local_read_size)[pos_in_vect] != 0);

			size = 0;
			pos_in_vect++;
			t++;g++; //we go to the next read

		}

		assert( lines == lines3 );
		chunck_count++;

                if ( (chunck_count + 1) < chunck_number) total_parsing   += offset_end_buff + 1;
                else total_parsing   += offset_end_buff;

                if ((siz2read - total_parsing) < DEFAULT_INBUF_SIZE)
                        read_buffer_sz = siz2read - total_parsing;
                else read_buffer_sz = DEFAULT_INBUF_SIZE;

                offset_in_file  += offset_end_buff + 1;
                free(buffer_r);
	}

	assert(total_parsing == siz2read);
	MPI_File_close(&mpi_fd);	

}

///Function used to evaluate the number, size, number of reads and starting offset of the chunks
//Parameters (ordered):	pointer on the vector that has the starting offset of each chunk for f1 
//			pointer on the vector that has the starting offset of each chunk for f2 
//			pointer on the vector that has the size of each chunk for f1 (in bytes)
//			pointer on the vector that has the size of each chunk for f2 (in bytes)
//			pointer on the vector that has the number of reads in each chunk for f1
//			pointer on the vector that has the number of reads in each chunk for f2
//			pointer on the vector that has the size of each read for f1
//			pointer on the vector that has the size of each read for f2
//			pointer on the vector that has the starting offset of each read for f1
//			pointer on the vector that has the starting offset of each read for f2
//			rank of the running process
//			number of processes used
//			number of reads in the size given to the running process
//			total number of reads in the file
//			maximum size of a chunk
//			number of chunks needed by the file
//quick workfllow : 	every process waits for the previous one to end him info except rank 0
//			rank 0 browses his reads and gets the chunk info
//			when he hits maxsiz, he send the current info to the next process
//			next processes does the same until every read is taken into account
//			then a last chunk is filled with the remaining bases
//			display some stats about the time it took to do all this
void find_chunks_info_trim(	size_t *begin_offset_chunk,
				size_t *begin_offset_chunk_2,
				size_t *chunk_size,
				size_t *chunk_size_2,
				size_t *reads_in_chunk,
				size_t *reads_in_chunk_2,
				int *local_read_size,
				int *local_read_size_2,
				size_t *local_read_bytes,
				size_t *local_read_bytes_2,
				size_t *local_read_offsets,
				size_t *local_read_offsets_2,
				int rank_num,
				int proc_num,
				size_t local_num_reads,
				size_t local_num_reads_2,
				off_t maxsiz,
				size_t *chunk_count){
	
	//non MPI related resources
	size_t nb_reads_to_send	= 0;
	size_t nb_reads_to_recv	= 0;
	int reads_type_to_send	= 0; 	// use to know if we shall send forward (0) or backward (1)
	int reads_type_to_recv	= 0; 	// use to know if we shall recieve forward (0) or backward (1)
	int *sizes_to_send	= NULL;
	int *sizes_to_recv	= NULL;
	int *p_sizes  		= NULL; //reserved pointer
	int *p_sizes_2  	= NULL; //reserved pointer
	
	size_t *p_bytes  	= NULL; //reserved pointer
	size_t *p_bytes_2  	= NULL; //reserved pointer
	size_t u1 		= 0;
	size_t local_read_min;
	size_t *bytes_to_send	= NULL;
	size_t *bytes_to_recv	= NULL;
	size_t *p_offset 	= NULL; //reserved pointer
	size_t *p_offset_2 	= NULL; //reserved pointer
	size_t reads_recieved	= 0;
	size_t reads_recieved_2	= 0;
	size_t *offsets_to_send	= NULL;
	size_t *offsets_to_recv	= NULL;
	size_t counter_bases  	= 0;
	size_t bytes_in_chunk 	= 0, bytes_in_chunk_2 = 0;
	size_t index_in_chunk 	= 0;
	size_t begin_offset 		= 0, begin_offset_2	= 0;
	size_t bases_previous_chunk     = 0;
	size_t offset_previous_chunk 	= 0, offset_previous_chunk_2 = 0;
	size_t size_previous_chunk 	= 0, size_previous_chunk_2 = 0;
	size_t x 			=0,y=0; 	// iterators of the number of reads in each file
	size_t read1=0,read2=0;


	if (rank_num > 0){
		// we wait the previous rank to send the final size chunk
		// and offset of the chunk
		mpi_transfer_size_t(&bases_previous_chunk, 1, rank_num - 1, 0, 0, MPI_COMM_WORLD);

		mpi_transfer_size_t(&offset_previous_chunk, 1, rank_num - 1, 1, 0, MPI_COMM_WORLD);

		mpi_transfer_size_t(&offset_previous_chunk_2, 1, rank_num - 1, 2, 0, MPI_COMM_WORLD);

		mpi_transfer_size_t(&size_previous_chunk, 1, rank_num - 1, 3, 0, MPI_COMM_WORLD);

		mpi_transfer_size_t(&size_previous_chunk_2, 1, rank_num - 1, 4, 0, MPI_COMM_WORLD);

		//we send the type or reads we are going to send
		MPI_Recv(&reads_type_to_recv,
				1,
				MPI_INT,
				rank_num - 1,
				5,
				MPI_COMM_WORLD,
				MPI_STATUS_IGNORE);

		//we send the size of the vector for the recieving part
		mpi_transfer_size_t(&nb_reads_to_recv, 1, rank_num - 1, 6, 0, MPI_COMM_WORLD);

		if ( reads_type_to_recv == 0){
			//we recieve for forward reads part
			reads_recieved 		= nb_reads_to_recv;
			reads_recieved_2 	= 0;
		}
		else{
			//we recieve for backward reads part
			reads_recieved 		= 0;
			reads_recieved_2 	= nb_reads_to_recv;
		}

		if (nb_reads_to_recv > SIZE_MAX / sizeof(size_t) ||
		    nb_reads_to_recv > SIZE_MAX / sizeof(int)) {
			fprintf(stderr, "received read count exceeds local allocation limits\n");
			MPI_Abort(MPI_COMM_WORLD, 1);
		}
		//here we malloc the size
		sizes_to_recv 		= realloc(sizes_to_recv, nb_reads_to_recv * sizeof(int));
		bytes_to_recv 		= realloc(bytes_to_recv, nb_reads_to_recv * sizeof(size_t));
		offsets_to_recv 	= realloc(offsets_to_recv, nb_reads_to_recv * sizeof(size_t));

		assert(nb_reads_to_recv == 0 || sizes_to_recv != NULL);
		assert(nb_reads_to_recv == 0 || bytes_to_recv != NULL);
		assert(nb_reads_to_recv == 0 || offsets_to_recv != NULL);

		//we send the vector of offsets to the next rank
		mpi_transfer_size_t(offsets_to_recv, nb_reads_to_recv, rank_num - 1, 7, 0, MPI_COMM_WORLD);

		//we send the vector of sizes to the next rank
		transfer_read_array(sizes_to_recv, nb_reads_to_recv, sizeof(int),
				MPI_INT, rank_num - 1, 8, 0);

		mpi_transfer_size_t(bytes_to_recv, nb_reads_to_recv, rank_num - 1, 9, 0, MPI_COMM_WORLD);

		// we send read1 and read2
		// number of reads already parsed
		mpi_transfer_size_t(&read1, 1, rank_num - 1, 10, 0, MPI_COMM_WORLD);

		mpi_transfer_size_t(&read2, 1, rank_num - 1, 11, 0, MPI_COMM_WORLD);

	}

	if (rank_num == 0){
		
		// here you find which file buffer of the rank 0 holds the least reads
		local_read_min = min(local_num_reads, local_num_reads_2);

		if(local_num_reads_2 == local_read_min) {
			nb_reads_to_send 	= (local_num_reads - local_read_min);
			reads_type_to_send 	= 0;
		}
		else {
			nb_reads_to_send 	= (local_num_reads_2 - local_read_min);
			reads_type_to_send	= 1;
		}
		for (u1 = 0; u1 < local_read_min; u1++){

			if (u1 >= 1){
				assert(*(local_read_offsets + x)   != *(local_read_offsets + x - 1));
				assert(*(local_read_offsets_2 + y) != *(local_read_offsets_2 + y - 1));
			}

			// we for offsets multiple of maxsize
			if (counter_bases == 0){
				begin_offset 	= *(local_read_offsets + x);
				begin_offset_2 	= *(local_read_offsets_2 + y);
			}

			assert( (*(local_read_size + x)) != 0 );
			assert( (*(local_read_bytes + x)) != 0 );

			counter_bases 	+= *(local_read_size + x);
			bytes_in_chunk  += *(local_read_bytes + x);
			x++;read1++;

			assert( (*(local_read_size_2 + y)) != 0 );
			assert( (*(local_read_bytes_2 + y)) != 0 );

			counter_bases	 += *(local_read_size_2 + y);
			bytes_in_chunk_2 += *(local_read_bytes_2 + y);
			y++;read2++;

			if (maxsiz < 0 || counter_bases > (size_t)maxsiz){

				assert( read1 == read2 );

				//the current chunk is full
				//then we have the number of bases wanted
				begin_offset_chunk[index_in_chunk] 		= begin_offset;
				begin_offset_chunk_2[index_in_chunk] 		= begin_offset_2;
				chunk_size[index_in_chunk]    			= bytes_in_chunk;
				chunk_size_2[index_in_chunk] 	   		= bytes_in_chunk_2;
				reads_in_chunk[index_in_chunk]	   		= read1;
				reads_in_chunk_2[index_in_chunk]   		= read2;
				*chunk_count 			   += 1;
				index_in_chunk 			   += 1;
				//we reset counter of bases
				counter_bases  		= 0;
				bytes_in_chunk		= 0;
				bytes_in_chunk_2	= 0;
				//read_nb				= 0;
				read1				= 0;
				read2				= 0;
			}
		} //end for loop on local_read_min
	}//end if rank_num == 0
	else{

		//receive the info about the current chunk being filled
		counter_bases 			= bases_previous_chunk;
		bytes_in_chunk 			= size_previous_chunk;
		bytes_in_chunk_2 		= size_previous_chunk_2;
		begin_offset			= offset_previous_chunk;
		begin_offset_2			= offset_previous_chunk_2;
		///receive the nb of reads sent
		//malloc a vector to its size
		//fill it with the sent data
		//redo the calculus of the nb of reads to treat and to send
		//once you get that new number, do the rest of the treatments
		//once you're finished check that everything went smoothly and send the right nb ofreads to the next rank.
		x=0; y=0;
		size_t counter_tmp = 0;
		size_t previous_offset = 0, previous_offset_2 = 0;
		///here you find which file buffer of the rank 0 that holds the last reads

		//we test if for the last rank the reads are equal
		if (rank_num == (proc_num - 1))
			assert((local_num_reads + reads_recieved) == (local_num_reads_2 + reads_recieved_2));

		local_read_min = min( local_num_reads + reads_recieved, local_num_reads_2 + reads_recieved_2);

		if ( (local_num_reads_2 + reads_recieved_2) == local_read_min ) {
			nb_reads_to_send 	= (local_num_reads + reads_recieved) - local_read_min;
			reads_type_to_send 	= 0; //we send forward
		}
		else {
			nb_reads_to_send 	= (local_num_reads_2 + reads_recieved_2) - local_read_min;
			reads_type_to_send	= 1; //we send backward
		}

		// here we initialyze p_offset and p_sizes
		// according to recieve part
		if ( reads_type_to_recv == 0){
			// we recieve from forward reads part
			p_offset		= offsets_to_recv;
			p_sizes		= sizes_to_recv;
			p_bytes		= bytes_to_recv;

			p_offset_2	= local_read_offsets_2;
			p_sizes_2	= local_read_size_2;
			p_bytes_2	= local_read_bytes_2;
		}
		else{
			// we recieve from backward reads part
			p_offset	= local_read_offsets;
			p_sizes		= local_read_size;
			p_bytes		= local_read_bytes;

			p_offset_2	= offsets_to_recv;
			p_sizes_2	= sizes_to_recv;
			p_bytes_2	= bytes_to_recv;
		}

		for (u1 = 0; u1 < local_read_min; u1++){

			// when we reached the number of reads recieved
			// we switch of vector and pass to the local vector
			if (counter_tmp == nb_reads_to_recv){

				if ( reads_type_to_recv == 0){
					p_offset	= local_read_offsets;
					p_sizes		= local_read_size;
					p_bytes		= local_read_bytes;
					x = 0; //only pos in forward buff are reset
				}
				else{
					p_offset_2	= local_read_offsets_2;
					p_sizes_2	= local_read_size_2;
					p_bytes_2	= local_read_bytes_2;
					y = 0; //only pos in backward buff are reset
				}
			} //end condition switch

			if (u1 >= 1) {
				assert(p_offset[x] != previous_offset);
				assert(p_offset_2[y] != previous_offset_2);
			}
			previous_offset = p_offset[x];
			previous_offset_2 = p_offset_2[y];
			//we for offsets multiple of maxsize
			if (counter_bases == 0){
				begin_offset 	= *(p_offset + x);
				begin_offset_2 	= *(p_offset_2 + y);
			}

			counter_bases 	+= *(p_sizes + x);
			bytes_in_chunk  += *(p_bytes + x);
			x++; read1++;

			counter_bases	 += *(p_sizes_2 + y);
			bytes_in_chunk_2 += *(p_bytes_2 + y);
			y++; read2++;
			counter_tmp++;

			if (maxsiz < 0 || counter_bases > (size_t)maxsiz){

				assert( read1 == read2 );

				//the current chunk is full
				//then we have the number of bases wanted
				begin_offset_chunk[index_in_chunk] 		= begin_offset;
				begin_offset_chunk_2[index_in_chunk] 		= begin_offset_2;
				chunk_size[index_in_chunk]    			= bytes_in_chunk;
				chunk_size_2[index_in_chunk] 	   		= bytes_in_chunk_2;

				reads_in_chunk[index_in_chunk]	   		= read1;
				reads_in_chunk_2[index_in_chunk]   		= read2;
				*chunk_count		+= 1;
				index_in_chunk 		+= 1;
				//we reset counter of bases
				counter_bases  		= 0;
				bytes_in_chunk 		= 0;
				bytes_in_chunk_2	= 0;
				read1			= 0;
				read2			= 0;
			}
		} 	// end for loop

		//free(offsets_to_recv);
		//free(sizes_to_recv);
	} // end else
	

	if (rank_num == (proc_num - 1) && read1 > 0) {

		// we complete the last chunk
		// with the last reads
		begin_offset_chunk[index_in_chunk] 	= begin_offset;
		begin_offset_chunk_2[index_in_chunk]	= begin_offset_2;
		chunk_size[index_in_chunk] 		= bytes_in_chunk;
		chunk_size_2[index_in_chunk]		= bytes_in_chunk_2;

		// the total num reads in the file is : grand_total_num_reads
		// grand total - sum from 0 to index in chunk -1 = num reads in that chunk
		size_t i_chunks	 	= 0;
		size_t sum_reads 	= 0;
		size_t sum_reads_2	= 0;

		for(i_chunks = 0; i_chunks < index_in_chunk; i_chunks++){
			sum_reads 	+= reads_in_chunk[i_chunks];
			sum_reads_2 += reads_in_chunk_2[i_chunks];
		}

		reads_in_chunk[index_in_chunk]		= read1;
		reads_in_chunk_2[index_in_chunk]	= read2;

		index_in_chunk 	+=1;
		*chunk_count 	+=1;

	}
	if (rank_num < (proc_num -1)){

		//we send to rank + 1
		mpi_transfer_size_t(&counter_bases, 1, rank_num + 1, 0, 1, MPI_COMM_WORLD);

		mpi_transfer_size_t(&begin_offset, 1, rank_num + 1, 1, 1, MPI_COMM_WORLD);

		mpi_transfer_size_t(&begin_offset_2, 1, rank_num + 1, 2, 1, MPI_COMM_WORLD);

		mpi_transfer_size_t(&bytes_in_chunk, 1, rank_num + 1, 3, 1, MPI_COMM_WORLD);

		mpi_transfer_size_t(&bytes_in_chunk_2, 1, rank_num + 1, 4, 1, MPI_COMM_WORLD);

		//we send the type or reads we are going to send
		MPI_Send(&reads_type_to_send,
				1,
				MPI_INT,
				rank_num + 1,
				5,
				MPI_COMM_WORLD);

		// we send the size of the vector for the recieving part
		mpi_transfer_size_t(&nb_reads_to_send, 1, rank_num + 1, 6, 1, MPI_COMM_WORLD);

		if ( reads_type_to_send == 0){
			offsets_to_send	= local_read_offsets + local_read_min - reads_recieved;
			sizes_to_send 	= local_read_size + local_read_min - reads_recieved;
			bytes_to_send	= local_read_bytes + local_read_min - reads_recieved;
		}
		else {
			offsets_to_send	= local_read_offsets_2 + local_read_min - reads_recieved_2;
			sizes_to_send 	= local_read_size_2 + local_read_min - reads_recieved_2;
			bytes_to_send	= local_read_bytes_2 + local_read_min - reads_recieved_2;
		}
		// we send the vector of offsets to the next rank

		mpi_transfer_size_t(offsets_to_send, nb_reads_to_send, rank_num + 1, 7, 1, MPI_COMM_WORLD);

		//we send the vector of sizes to the next rank
		transfer_read_array(sizes_to_send, nb_reads_to_send, sizeof(int),
				MPI_INT, rank_num + 1, 8, 1);

		mpi_transfer_size_t(bytes_to_send, nb_reads_to_send, rank_num + 1, 9, 1, MPI_COMM_WORLD);

		// we send read1 and read2
		// number of reads already parsed
		mpi_transfer_size_t(&read1, 1, rank_num + 1, 10, 1, MPI_COMM_WORLD);

		mpi_transfer_size_t(&read2, 1, rank_num + 1, 11, 1, MPI_COMM_WORLD);

	}


	free(sizes_to_recv);
	free(bytes_to_recv);
	free(offsets_to_recv);

}


void find_chunks_info(  size_t *begin_offset_chunk,
			size_t *chunk_size,
			size_t *reads_in_chunk,
			int *local_read_size,
			size_t *local_read_bytes,
			size_t *local_read_offsets,
			int rank_num,
			int proc_num,
			size_t local_num_reads,
			off_t maxsiz,
			size_t *chunk_count){

	//non MPI related resources	
	size_t nb_reads_to_send		= 0;
	size_t nb_reads_to_recv		= 0;
	int reads_type_to_send		= 0; 	// use to know if we shall send forward (0) or backward (1)
	int reads_type_to_recv		= 0; 	// use to know if we shall recieve forward (0) or backward (1)
	int *sizes_to_send		= NULL;
	int *sizes_to_recv		= NULL;
	int *p_sizes  			= NULL; //reserved pointer
	size_t *p_bytes  		= NULL; //reserved pointer
	size_t u1			= 0;
	size_t local_read_min		= 0;
	size_t *bytes_to_send		= NULL;
	size_t *bytes_to_recv		= NULL;
	size_t *p_offset 		= NULL; //reserved pointer
	size_t reads_recieved		= 0;
	size_t *offsets_to_send		= NULL;
	size_t *offsets_to_recv		= NULL;
	size_t counter_bases  	 	= 0;
	size_t bytes_in_chunk 	 	= 0;
	size_t index_in_chunk 		= 0;
	size_t begin_offset 		= 0;
	size_t bases_previous_chunk 	= 0;
	size_t offset_previous_chunk 	= 0;
	size_t size_previous_chunk 	= 0;
	size_t x=0; 					// iterators of the number of reads in each file
	size_t read1=0;

	

	if (rank_num > 0){
		// we wait the previous rank to send the final size chunk
		// and offset of the chunk
		mpi_transfer_size_t(&bases_previous_chunk, 1, rank_num - 1, 0, 0, MPI_COMM_WORLD);

		mpi_transfer_size_t(&offset_previous_chunk, 1, rank_num - 1, 1, 0, MPI_COMM_WORLD);

		mpi_transfer_size_t(&size_previous_chunk, 1, rank_num - 1, 2, 0, MPI_COMM_WORLD);

		//we send the type or reads we are going to send
		MPI_Recv(&reads_type_to_recv,
				1,
				MPI_INT,
				rank_num - 1,
				3,
				MPI_COMM_WORLD,
				MPI_STATUS_IGNORE);

		//we send the size of the vector for the recieving part
		mpi_transfer_size_t(&nb_reads_to_recv, 1, rank_num - 1, 4, 0, MPI_COMM_WORLD);

		//we recieve for forward reads part
		reads_recieved 		= nb_reads_to_recv;
		
		if (nb_reads_to_recv > SIZE_MAX / sizeof(size_t) ||
		    nb_reads_to_recv > SIZE_MAX / sizeof(int)) {
			fprintf(stderr, "received read count exceeds local allocation limits\n");
			MPI_Abort(MPI_COMM_WORLD, 1);
		}
		//here we malloc the size
		sizes_to_recv 		= realloc(sizes_to_recv, nb_reads_to_recv * sizeof(int));
		bytes_to_recv 		= realloc(bytes_to_recv, nb_reads_to_recv * sizeof(size_t));
		offsets_to_recv 	= realloc(offsets_to_recv, nb_reads_to_recv * sizeof(size_t));

		assert(nb_reads_to_recv == 0 || sizes_to_recv != NULL);
		assert(nb_reads_to_recv == 0 || bytes_to_recv != NULL);
		assert(nb_reads_to_recv == 0 || offsets_to_recv != NULL);

		//we send the vector of offsets to the next rank
		mpi_transfer_size_t(offsets_to_recv, nb_reads_to_recv, rank_num - 1, 5, 0, MPI_COMM_WORLD);

		//we send the vector of sizes to the next rank
		transfer_read_array(sizes_to_recv, nb_reads_to_recv, sizeof(int),
				MPI_INT, rank_num - 1, 6, 0);

		mpi_transfer_size_t(bytes_to_recv, nb_reads_to_recv, rank_num - 1, 7, 0, MPI_COMM_WORLD);

		// we send read1 and read2
		// number of reads already parsed
		mpi_transfer_size_t(&read1, 1, rank_num - 1, 8, 0, MPI_COMM_WORLD);

	}

	if (rank_num == 0){
		
		// here you find which file buffer of the rank 0 holds the least reads
		local_read_min = local_num_reads;

		// we are only in forward
		reads_type_to_send 	= 0;
		
		for (u1 = 0; u1 < local_read_min; u1++){

			if (u1 >= 1){
				assert(*(local_read_offsets + x)   != *(local_read_offsets + x - 1));
			}

			// we for offsets multiple of maxsize
			if (counter_bases == 0){
				begin_offset 	= *(local_read_offsets + x);
			}

			assert( (*(local_read_size + x)) != 0 );
			assert( (*(local_read_bytes + x)) != 0 );

			counter_bases 	+= *(local_read_size + x);
			bytes_in_chunk  += *(local_read_bytes + x);
			x++;read1++;
			
			if (maxsiz < 0 || counter_bases > (size_t)maxsiz){

				//the current chunk is full
				//then we have the number of bases wanted
				begin_offset_chunk[index_in_chunk] 		= begin_offset;
				chunk_size[index_in_chunk] 	   		= bytes_in_chunk;
				reads_in_chunk[index_in_chunk]	   		= read1;
				*chunk_count 			   += 1;
				index_in_chunk 			   += 1;
				//we reset counter of bases
				counter_bases  		= 0;
				bytes_in_chunk		= 0;
				read1				= 0;
			}
		} //end for loop on local_read_min
	}//end if rank_num == 0
	else{

		//receive the info about the current chunk being filled
		counter_bases 		= bases_previous_chunk;
		bytes_in_chunk 		= size_previous_chunk;
		begin_offset		= offset_previous_chunk;
		
		///receive the nb of reads sent
		//malloc a vector to its size
		//fill it with the sent data
		//redo the calculus of the nb of reads to treat and to send
		//once you get that new number, do the rest of the treatments
		//once you're finished check that everything went smoothly and send the right nb ofreads to the next rank.
		x=0; 
		size_t counter_tmp = 0;
		size_t previous_offset = 0;
		///here you find which file buffer of the rank 0 that holds the last reads

		local_read_min = local_num_reads + reads_recieved;

		
		nb_reads_to_send 	= (local_num_reads + reads_recieved) - local_read_min;
		reads_type_to_send 	= 0; //we send forward
		
		// here we initialyze p_offset and p_sizes
		// according to recieve part
		// we recieve from forward reads part
		p_offset	= offsets_to_recv;
		p_sizes		= sizes_to_recv;
		p_bytes		= bytes_to_recv;
		
		for (u1 = 0; u1 < local_read_min; u1++){

			// when we reached the number of reads recieved
			// we switch of vector and pass to the local vector
			if (counter_tmp == nb_reads_to_recv){

					p_offset	= local_read_offsets;
					p_sizes		= local_read_size;
					p_bytes		= local_read_bytes;
					x 			= 0; //only pos in forward buff are reset
			} //end condition switch

			if (u1 >= 1) assert(p_offset[x] != previous_offset);
			previous_offset = p_offset[x];

			//we for offsets multiple of maxsize
			if (counter_bases == 0){
				begin_offset 	= *(p_offset + x);
			}

			counter_bases 	+= *(p_sizes + x);
			bytes_in_chunk  += *(p_bytes + x);
			x++; read1++;

			counter_tmp++;

			if (maxsiz < 0 || counter_bases > (size_t)maxsiz){

				//the current chunk is full
				//then we have the number of bases wanted
				begin_offset_chunk[index_in_chunk] 		= begin_offset;
				chunk_size[index_in_chunk] 	   			= bytes_in_chunk;
				
				reads_in_chunk[index_in_chunk]	   		= read1;
				*chunk_count		+= 1;
				index_in_chunk 		+= 1;
				//we reset counter of bases
				counter_bases  		= 0;
				bytes_in_chunk 		= 0;
				//read_nb				= 0;
				read1				= 0;
				
			}
		} 	// end for loop

		//free(offsets_to_recv);
		//free(sizes_to_recv);
	} // end else
	

	if (rank_num == (proc_num - 1) && read1 > 0) {

		// we complete the last chunk
		// with the last reads
		begin_offset_chunk[index_in_chunk] 		= begin_offset;
		chunk_size[index_in_chunk] 				= bytes_in_chunk;
		
		// the total num reads in the file is : grand_total_num_reads
		// grand total - sum from 0 to index in chunk -1 = num reads in that chunk
		size_t i_chunks	 	= 0;
		size_t sum_reads 	= 0;
		
		for(i_chunks = 0; i_chunks < index_in_chunk; i_chunks++){
			sum_reads 	+= reads_in_chunk[i_chunks];
		}

		reads_in_chunk[index_in_chunk]		= read1;
		
		index_in_chunk 	+=1;
		*chunk_count 	+=1;

	}
	if (rank_num < (proc_num -1)){

		//we send to rank + 1
		mpi_transfer_size_t(&counter_bases, 1, rank_num + 1, 0, 1, MPI_COMM_WORLD);

		mpi_transfer_size_t(&begin_offset, 1, rank_num + 1, 1, 1, MPI_COMM_WORLD);

		mpi_transfer_size_t(&bytes_in_chunk, 1, rank_num + 1, 2, 1, MPI_COMM_WORLD);

		//we send the type or reads we are going to send
		MPI_Send(&reads_type_to_send,
				1,
				MPI_INT,
				rank_num + 1,
				3,
				MPI_COMM_WORLD);

		// we send the size of the vector for the recieving part
		mpi_transfer_size_t(&nb_reads_to_send, 1, rank_num + 1, 4, 1, MPI_COMM_WORLD);

		if ( reads_type_to_send == 0){
			offsets_to_send	= local_read_offsets + local_read_min - reads_recieved;
			sizes_to_send 	= local_read_size + local_read_min - reads_recieved;
			bytes_to_send	= local_read_bytes + local_read_min - reads_recieved;
		}
		// we send the vector of offsets to the next rank

		mpi_transfer_size_t(offsets_to_send, nb_reads_to_send, rank_num + 1, 5, 1, MPI_COMM_WORLD);

		//we send the vector of sizes to the next rank
		transfer_read_array(sizes_to_send, nb_reads_to_send, sizeof(int),
				MPI_INT, rank_num + 1, 6, 1);

		mpi_transfer_size_t(bytes_to_send, nb_reads_to_send, rank_num + 1, 7, 1, MPI_COMM_WORLD);

		// we send read1 and read2
		// number of reads already parsed
		mpi_transfer_size_t(&read1, 1, rank_num + 1, 8, 1, MPI_COMM_WORLD);
	}

	free(sizes_to_recv);
	free(bytes_to_recv);
	free(offsets_to_recv);
}

/* The serialized index embeds pointers. Keep those structures private to each
 * rank, while pointing their large read-only arrays into the shared window. */
static void shared_mem2idx(int64_t length, uint8_t *mem, bwaidx_t *index)
{
	int64_t offset = 0;
	int i;
	bwt_t *bwt = malloc(sizeof(*bwt));
	bntseq_t *bns = malloc(sizeof(*bns));
	if (!bwt || !bns) {
		fprintf(stderr, "cannot allocate private index metadata\n");
		MPI_Abort(MPI_COMM_WORLD, 1);
	}
	memcpy(bwt, mem + offset, sizeof(*bwt));
	offset += sizeof(*bwt);
	bwt->bwt = (uint32_t *)(mem + offset);
	offset += bwt->bwt_size * 4;
	bwt->sa = (bwtint_t *)(mem + offset);
	offset += bwt->n_sa * sizeof(bwtint_t);

	memcpy(bns, mem + offset, sizeof(*bns));
	offset += sizeof(*bns);
	bns->ambs = (bntamb1_t *)(mem + offset);
	offset += bns->n_holes * sizeof(bntamb1_t);
	if (bns->n_seqs < 0 || (size_t)bns->n_seqs > SIZE_MAX / sizeof(*bns->anns)) {
		fprintf(stderr, "invalid sequence count in shared index\n");
		MPI_Abort(MPI_COMM_WORLD, 1);
	}
	bns->anns = malloc((bns->n_seqs ? (size_t)bns->n_seqs : 1) * sizeof(*bns->anns));
	if (!bns->anns) {
		fprintf(stderr, "cannot allocate private sequence metadata\n");
		MPI_Abort(MPI_COMM_WORLD, 1);
	}
	memcpy(bns->anns, mem + offset, (size_t)bns->n_seqs * sizeof(*bns->anns));
	offset += (int64_t)bns->n_seqs * sizeof(*bns->anns);
	for (i = 0; i < bns->n_seqs; i++) {
		bns->anns[i].name = (char *)(mem + offset);
		offset += strlen(bns->anns[i].name) + 1;
		bns->anns[i].anno = (char *)(mem + offset);
		offset += strlen(bns->anns[i].anno) + 1;
	}
	index->bwt = bwt;
	index->bns = bns;
	index->pac = mem + offset;
	offset += bns->l_pac / 4 + 1;
	if (offset != length) {
		fprintf(stderr, "invalid shared index length\n");
		MPI_Abort(MPI_COMM_WORLD, 1);
	}
	index->l_mem = length;
	index->mem = mem;
}

void free_shared_index_metadata(bwaidx_t *index)
{
	free(index->bns->anns);
	free(index->bns);
	free(index->bwt);
}

///Function used to map the reference genome whiwh will be used in the alignment.
//Parameters (ordered):	file containing the reference genoma
//			count of top level elements in the file
//			bwa parameter
//			i don't know what this is
//			pointer on he window of shared memory used to save the mapped indexes
void map_indexes(char *file_map, int *count, bwaidx_t *indix, int *ignore_alt, MPI_Win *win_shr, char *shared_mem)
{
	
	//MPI resources
	MPI_File fh_map; //file handle 
	MPI_Status status; 
	MPI_Info win_info; //information about the shared memory window
	MPI_Aint size_shr, map_size_aint;
	MPI_Comm comm_shr; //new commmunicator
	MPI_Offset size_map, m, size_tot; //offsets

	//non MPI related resources
	uint8_t *a,*addr,*addr_map;
	int rank_shr;	
	int res, c, disp_unit;
	//int bef,aft;

	MPI_Info_create(&win_info);
	MPI_Info_set(win_info, "alloc_shared_non_contig", "true");
       
	//FOR TEST
	// MPI_Info_set(win_info, "alloc_shared_non_contig", "false");
	// MPI_Info_set(win_info, "no_locks", "true");
	
 
        //FOR INTEL KNL   
	//MPI_Info_set(win_info, "alloc_shared_non_contig", "false");
        
	//create a new comunicator, and a window of shared memory associated to it
	//bef = MPI_Wtime();
	res = MPI_File_open(MPI_COMM_WORLD, file_map, MPI_MODE_RDONLY, MPI_INFO_NULL, &fh_map);
	assert(res == MPI_SUCCESS);
	res = MPI_File_get_size(fh_map, &size_map);
	assert(res == MPI_SUCCESS);
	/* The mapping is addressed locally and decoded with signed 64-bit offsets. */
	if (size_map <= 0 ||
	    (uintmax_t)size_map > (uintmax_t)SIZE_MAX ||
	    (uintmax_t)size_map > (uintmax_t)PTRDIFF_MAX ||
	    (uintmax_t)size_map > (uintmax_t)INT64_MAX) {
		fprintf(stderr, "index file %s has an unsupported size\n", file_map);
		MPI_Abort(MPI_COMM_WORLD, 1);
	}
	map_size_aint = (MPI_Aint)size_map;
	if (map_size_aint < 0 || (uintmax_t)map_size_aint != (uintmax_t)size_map) {
		fprintf(stderr, "index file %s is too large for an MPI shared window\n", file_map);
		MPI_Abort(MPI_COMM_WORLD, 1);
	}
	#ifdef OPEN_MPI
                if (strcmp(shared_mem, "numa") == 0)
                        res = MPI_Comm_split_type(MPI_COMM_WORLD, OMPI_COMM_TYPE_NUMA, 0, MPI_INFO_NULL, &comm_shr);
                if (strcmp(shared_mem, "l1") == 0)
                        res = MPI_Comm_split_type(MPI_COMM_WORLD, OMPI_COMM_TYPE_L1CACHE, 0, MPI_INFO_NULL, &comm_shr);
                if (strcmp(shared_mem, "l2") == 0)
                        res = MPI_Comm_split_type(MPI_COMM_WORLD, OMPI_COMM_TYPE_L2CACHE, 0, MPI_INFO_NULL, &comm_shr);
                if (strcmp(shared_mem, "l3") == 0)
                        res = MPI_Comm_split_type(MPI_COMM_WORLD, OMPI_COMM_TYPE_L3CACHE, 0, MPI_INFO_NULL, &comm_shr);
                if (strcmp(shared_mem, "socket") == 0)
                        res = MPI_Comm_split_type(MPI_COMM_WORLD, OMPI_COMM_TYPE_SOCKET, 0, MPI_INFO_NULL, &comm_shr);
                if (strcmp(shared_mem, "shared") == 0)
			res = MPI_Comm_split_type(MPI_COMM_WORLD, MPI_COMM_TYPE_SHARED, 0, MPI_INFO_NULL, &comm_shr);
		//default option is core 
		if (strcmp(shared_mem, "core") == 0)
                        res = MPI_Comm_split_type(MPI_COMM_WORLD, OMPI_COMM_TYPE_CORE, 0, MPI_INFO_NULL, &comm_shr);

        #endif
        #ifndef OPEN_MPI
		if (strcmp(shared_mem, "core") == 0){
			//we create a communicator by rank
			int rank_num = 0;
			res = MPI_Comm_rank(MPI_COMM_WORLD, &rank_num);
        		assert(res == MPI_SUCCESS);
			res = MPI_Comm_split(MPI_COMM_WORLD, rank_num, 0, &comm_shr);
		}
		if (strcmp(shared_mem, "shared") == 0)	
                	res = MPI_Comm_split_type(MPI_COMM_WORLD, MPI_COMM_TYPE_SHARED, 0, MPI_INFO_NULL, &comm_shr);
        #endif
	assert(res == MPI_SUCCESS);
	res = MPI_Comm_rank(comm_shr, &rank_shr);
	assert(res == MPI_SUCCESS);
	size_shr = (rank_shr == 0) ? map_size_aint : 0;
	res = MPI_Win_allocate_shared(size_shr, sizeof(char), win_info, comm_shr, &addr, win_shr);
	assert(res == MPI_SUCCESS);
	MPI_Info_free(&win_info);
	res = MPI_Win_shared_query(*win_shr, 0, &size_shr, &disp_unit, &addr_map);
	assert(res == MPI_SUCCESS);
	if (size_shr < map_size_aint || addr_map == NULL) {
		fprintf(stderr, "shared window is too small for index file %s\n", file_map);
		MPI_Abort(MPI_COMM_WORLD, 1);
	}

	/* Publish the loaded index before any rank reads the shared memory. */
	res = MPI_Win_lock_all(0, *win_shr);
	assert(res == MPI_SUCCESS);
	//fill this window with the information from the file
	m = size_map; a = addr_map; size_tot = 0;
	while (rank_shr == 0 && m > 0) {
		int read_size = m < INT_MAX/2 ? (int)m : INT_MAX/2;
		res = MPI_File_read(fh_map, a, read_size, MPI_UINT8_T, &status);
		assert(res == MPI_SUCCESS);
		res = MPI_Get_count(&status, MPI_UINT8_T, count);
		assert(res == MPI_SUCCESS);
		if (*count <= 0) {
			fprintf(stderr, "Unexpected end of index file %s\n", file_map);
			MPI_Abort(MPI_COMM_WORLD, 1);
			return;
		}
		m -= *count; a += *count; size_tot += *count; }
	assert(size_tot == 0 || size_tot == size_map);
	res = MPI_Win_sync(*win_shr);
	assert(res == MPI_SUCCESS);
	res = MPI_Barrier(comm_shr);
	assert(res == MPI_SUCCESS);
	res = MPI_Win_sync(*win_shr);
	assert(res == MPI_SUCCESS);
	res = MPI_Win_unlock_all(*win_shr);
	assert(res == MPI_SUCCESS);
	shared_mem2idx(size_map, addr_map, indix);
	if (*ignore_alt)
		for (c = 0; c < (*indix).bns->n_seqs; ++c)
		(*indix).bns->anns[c].is_alt = 0;

	res = MPI_File_close(&fh_map);
	assert(res == MPI_SUCCESS);
	res = MPI_Comm_free(&comm_shr);
	assert(res == MPI_SUCCESS);

}

// Function used to create the header of the .sam result file
// Parameters (ordered):	result file
//			bwa parameter
//			count of top level elements in the file
//			header string
//			rg = read group string
void create_sam_header(char *file_out, bwaidx_t *indix, int *count, char *hdr_line, char *rg_line, char *pg_line)
{

	//MPI resources
	MPI_File fh_out;
	MPI_Status status;

	//non MPI related resources
	//int bef,aft;
	int res;
	
	//the rank 0 takes care of that task
	
		int s, len;
		char *buff;
		struct stat stat_file_out;

		//We test if the output sam exists
		if ( stat(file_out, &stat_file_out)  != -1 ) {
		    res = MPI_File_delete(file_out, MPI_INFO_NULL);
		    assert(res == MPI_SUCCESS);
		}
				
		res = MPI_File_open(MPI_COMM_SELF, file_out,  MPI_MODE_CREATE|MPI_MODE_WRONLY , MPI_INFO_NULL, &fh_out);
		assert(res == MPI_SUCCESS);
		/* Add reference sequence lines */
		for (s = 0; s < (*indix).bns->n_seqs; ++s) {
			len = asprintf(&buff, "@SQ\tSN:%s\tLN:%d\n", (*indix).bns->anns[s].name, (*indix).bns->anns[s].len);
			res = MPI_File_write(fh_out, buff, len, MPI_CHAR, &status);
			assert(res == MPI_SUCCESS);
			res = MPI_Get_count(&status, MPI_CHAR, count);
			assert(res == MPI_SUCCESS);
			assert(*count == len);
			free(buff);
		}
		/* Add header lines */
		if (hdr_line != NULL) {
			len = asprintf(&buff, "%s\n", hdr_line);
			res = MPI_File_write(fh_out, buff, len, MPI_CHAR, &status);
			assert(res == MPI_SUCCESS);
			res = MPI_Get_count(&status, MPI_CHAR, count);
			assert(res == MPI_SUCCESS);
			assert(*count == len);
			free(buff);
		}
		/* Add read group line */
		if (rg_line != NULL) {
			len = asprintf(&buff, "%s\n", rg_line);
			res = MPI_File_write(fh_out, buff, len, MPI_CHAR, &status);
			assert(res == MPI_SUCCESS);
			res = MPI_Get_count(&status, MPI_CHAR, count);
			assert(res == MPI_SUCCESS);
			assert(*count == len);
			free(buff);
		}
		
		/* Add programm line */
        	if (pg_line != NULL) {
        		len = asprintf(&buff, "%s\n", pg_line);
        		res = MPI_File_write(fh_out, buff, len, MPI_CHAR, &status);
        		assert(res == MPI_SUCCESS);
        		res = MPI_Get_count(&status, MPI_CHAR, count);
        		assert(res == MPI_SUCCESS);
        		assert(*count == len);
        		free(buff);
        	}



		res = MPI_File_close(&fh_out);
		assert(res == MPI_SUCCESS);
	
}

void create_bam_header(char *file_out, bwaidx_t *indix, int *count, 
	char *hdr_line, char *rg_line, char *pg_line, int compression_level){

			int s = 0;
			int s1 = 0;
			int len = 0;
			struct stat stat_path;
			char *buff[(indix)->bns->n_seqs + 3];
			MPI_Status status;
			int res = 0;
			for (s = 0; s < (indix)->bns->n_seqs; s++) 
				len += asprintf(&buff[s], "@SQ\tSN:%s\tLN:%d\n", (indix)->bns->anns[s].name, (indix)->bns->anns[s].len);
			
			s1 = s;
			
			if (hdr_line != NULL) {
				len += asprintf(&buff[s++], "%s\n", hdr_line);
				s1++;	
			}
			if (rg_line != NULL) {
				len += asprintf(&buff[s++], "%s\n", rg_line);			
				s1++;
			}
			if (pg_line != NULL) {
                                len += asprintf(&buff[s++], "%s\n", pg_line);
                                s1++;
                        }

			char *buff_header = malloc(len + 1);
            		buff_header[len] = 0;
            		//int disp = 0;
			char *z = buff_header;
			char *z1;	
			
			for (s = 0; s < s1; s++){
				z1 = buff[s];
                		while (*z1) {*z++ = *z1++;}
				free(buff[s]);
			}	
            
            		BGZF *fp_header;
			fp_header = calloc(1, sizeof(BGZF));
			uint8_t *compressed_header = NULL;
			int compressed_size_header = 0;

			int block_length = MAX_BLOCK_SIZE;
			int bytes_written;
			int length = strlen(buff_header);

			fp_header->open_mode = 'w';
			fp_header->uncompressed_block_size = MAX_BLOCK_SIZE;
			fp_header->uncompressed_block = malloc(MAX_BLOCK_SIZE);
			fp_header->compressed_block_size = MAX_BLOCK_SIZE;
			fp_header->compressed_block = malloc(MAX_BLOCK_SIZE);
			fp_header->cache_size = 0;
			fp_header->block_address = 0;
			fp_header->block_offset = 0;
			fp_header->block_length = 0;
			fp_header->compress_level = compression_level < 0? Z_DEFAULT_COMPRESSION : compression_level; 
			if (fp_header->compress_level > 9) fp_header->compress_level = Z_DEFAULT_COMPRESSION;

			const bgzf_byte_t *input = (void *)buff_header;

			if (fp_header->uncompressed_block == NULL) {
				fp_header->uncompressed_block = malloc(fp_header->uncompressed_block_size);
			}

			block_length = fp_header->uncompressed_block_size;
			bytes_written = 0;

			while (bytes_written < length) {
				int copy_length = bgzf_min(block_length - fp_header->block_offset, length - bytes_written);
				bgzf_byte_t* buffer = fp_header->uncompressed_block;
				memcpy(buffer + fp_header->block_offset, input, copy_length);
				fp_header->block_offset += copy_length;
				input += copy_length;
				bytes_written += copy_length;
				
				while (fp_header->block_offset > 0) {
					int block_length;
					block_length = deflate_block(fp_header, fp_header->block_offset);
					assert(block_length > 0);
					uint8_t *grown = realloc(compressed_header, compressed_size_header + (size_t)block_length);
					assert(grown != NULL);
					compressed_header = grown;
					memcpy(compressed_header + compressed_size_header, fp_header->compressed_block, block_length);
					compressed_size_header += block_length;
					fp_header->block_address += block_length;
				}
			}
			free(buff_header);

			if ( stat(file_out, &stat_path)  != -1 ) {
		        res = MPI_File_delete(file_out, MPI_INFO_NULL);
               	assert(res == MPI_SUCCESS);
            }

			MPI_File fh_out_h;
		    	res = MPI_File_open(MPI_COMM_SELF, file_out, MPI_MODE_CREATE|MPI_MODE_WRONLY|MPI_MODE_APPEND, MPI_INFO_NULL, &fh_out_h);
            		assert(res == MPI_SUCCESS);
 			size_t compSize = compressed_size_header;
			res = MPI_File_write(fh_out_h, compressed_header, compSize, MPI_BYTE, &status);
			assert(res == MPI_SUCCESS);
			res = MPI_Get_count(&status, MPI_BYTE, count);
			assert(res == MPI_SUCCESS);
			assert(*count == (int)compSize);
			res = MPI_File_close(&fh_out_h);
		    	assert(res == MPI_SUCCESS);
			free(compressed_header);
			free(fp_header->uncompressed_block);
			free(fp_header->compressed_block);
			free(fp_header);

}

void create_bam_header_by_chr_file(char *file_out[], bwaidx_t *indix, int *count, char *hdr_line, char *rg_line, char *pg_line, int rank_num, int compression_level, int dofixmate){


		
        //MPI_Status status;
	int s = 0;
	int i = 0;
	int len = 0;
	int res = 0;
        //char *buff;
        struct stat stat_file_out;
	int incrmnt = 0;
	if (!dofixmate) incrmnt += 1;

	if (rank_num == 0) {

		// Remove sam files if already exists      
		for (s = 0; s < (indix)->bns->n_seqs + incrmnt; ++s) {
			if ( stat(file_out[s], &stat_file_out)  != -1 ) {
			        res = MPI_File_delete(file_out[s], MPI_INFO_NULL);
                                assert(res == MPI_SUCCESS);
		        }
		}
		
		

                int s1 = 0;
                //struct stat stat_path;
                char *buff[(indix)->bns->n_seqs + 3];
                MPI_Status status;
                        
                for (s = 0; s < (indix)->bns->n_seqs; s++)
                	len += asprintf(&buff[s], "@SQ\tSN:%s\tLN:%d\n", (indix)->bns->anns[s].name, (indix)->bns->anns[s].len);

                s1 = s;

                if (hdr_line != NULL) {
                	len += asprintf(&buff[s++], "%s\n", hdr_line);
                        s1++;
                }
                if (rg_line != NULL) {
                        len += asprintf(&buff[s++], "%s\n", rg_line);
                        s1++;
                }
		if (pg_line != NULL) {
                        len += asprintf(&buff[s++], "%s\n", pg_line);
                        s1++;
                }

                char *buff_header = malloc(len + 1);
                buff_header[len] = 0;
                //int disp = 0;
                char *z = buff_header;
                char *z1;

                for (s = 0; s < s1; s++){
                       z1 = buff[s];
                       while (*z1) {*z++ = *z1++;}
                       free(buff[s]);
                }

		

                        BGZF *fp_header;
                        fp_header = calloc(1, sizeof(BGZF));
                        uint8_t *compressed_header = NULL;
                        int compressed_size_header = 0;

                        int block_length = MAX_BLOCK_SIZE;
                        int bytes_written;
                        int length = strlen(buff_header);

                        fp_header->open_mode = 'w';
                        fp_header->uncompressed_block_size = MAX_BLOCK_SIZE;
                        fp_header->uncompressed_block = malloc(MAX_BLOCK_SIZE);
                        fp_header->compressed_block_size = MAX_BLOCK_SIZE;
                        fp_header->compressed_block = malloc(MAX_BLOCK_SIZE);
                        fp_header->cache_size = 0;
                        fp_header->block_address = 0;
                        fp_header->block_offset = 0;
                        fp_header->block_length = 0;
                        fp_header->compress_level = compression_level < 0? Z_DEFAULT_COMPRESSION : compression_level;
			if (fp_header->compress_level > 9) fp_header->compress_level = Z_DEFAULT_COMPRESSION;

                        const bgzf_byte_t *input = (void *)buff_header;

                        if (fp_header->uncompressed_block == NULL) {
                                fp_header->uncompressed_block = malloc(fp_header->uncompressed_block_size);
                        }

                        block_length = fp_header->uncompressed_block_size;
                        bytes_written = 0;

                        while (bytes_written < length) {
                                int copy_length = bgzf_min(block_length - fp_header->block_offset, length - bytes_written);
                                bgzf_byte_t* buffer = fp_header->uncompressed_block;
                                memcpy(buffer + fp_header->block_offset, input, copy_length);
                                fp_header->block_offset += copy_length;
                                input += copy_length;
                                bytes_written += copy_length;

                                while (fp_header->block_offset > 0) {
                                        int block_length;
                                        block_length = deflate_block(fp_header, fp_header->block_offset);
                                        assert(block_length > 0);
                                        uint8_t *grown = realloc(compressed_header, compressed_size_header + (size_t)block_length);
                                        assert(grown != NULL);
                                        compressed_header = grown;
                                        memcpy(compressed_header + compressed_size_header, fp_header->compressed_block, block_length);
                                        compressed_size_header += block_length;
                                        fp_header->block_address += block_length;
                                }
                        }
                        free(buff_header);

		for (i = 0; i < (indix)->bns->n_seqs + incrmnt; ++i) {                        
                        MPI_File fh_out_h;
                        res = MPI_File_open(MPI_COMM_SELF, file_out[i], MPI_MODE_CREATE|MPI_MODE_WRONLY|MPI_MODE_APPEND, MPI_INFO_NULL, &fh_out_h);
                        assert(res == MPI_SUCCESS);
                        size_t compSize = compressed_size_header;
                        res = MPI_File_write(fh_out_h, compressed_header, compSize, MPI_BYTE, &status);
                        assert(res == MPI_SUCCESS);
                        res = MPI_Get_count(&status, MPI_BYTE, count);
                        assert(res == MPI_SUCCESS);
                        assert(*count == (int)compSize);
                        res = MPI_File_close(&fh_out_h);
                        assert(res == MPI_SUCCESS);
		}
                free(compressed_header);
                free(fp_header->uncompressed_block);
                free(fp_header->compressed_block);
                free(fp_header);
	}
}



/****************************************
 *  
 *       Thread Structures and functions
 *  
 ****************************************/

void *call_fixmate(void *threadarg){


        struct thread_data *my_data;
        my_data = (struct thread_data *) threadarg;
        //size_t total_sam_line = 0;
        size_t n, m;
        //char currentLine[MAX_CHAR_SIZE];
        bwaidx_t *indix_tmp = my_data->indix_thr;
        bseq1_t *seqs =  my_data->seqs_thr;
        //int current_sam_line1 = 0;
        //int start = my_data->start_index_seqs;

        //int current_sam_line2=0;

        n = my_data->thread_id * 2;
        m = my_data->thread_id * 2 + 1;
        int incr = my_data->total_thread * 2;
        int total_reads_parsed = 0;
	int total_reads_per_thread =  my_data->total_reads / my_data->total_thread;
        int read_num_1 = 0;
        int read_num_2 = 0;
        int tmp = 0;
        if ( my_data->thread_id == ( my_data->total_thread - 1 ))
                total_reads_per_thread = my_data->total_reads - ( total_reads_per_thread * (my_data->total_thread - 1));

        do {
                read_num_1=0;
                read_num_2=0;
		fixmate (&(seqs[n]), &(seqs[m]), &read_num_1, &read_num_2, indix_tmp);

                tmp += read_num_1 + read_num_2;
                n = n + incr;
                m = m + incr;
                //current_sam_line1=0;
                //current_sam_line2=0;
                total_reads_parsed = total_reads_parsed + 2;
        } while ( ( m < my_data->total_reads) );
        my_data->total_lines = tmp;
        pthread_exit((void *)&my_data);

}

void *compress_thread(void *threadarg){

        struct thread_data_compress *my_data;
        my_data = (struct thread_data_compress *) threadarg;
        int compression_level = my_data->comp_level;
        //int rank_num = my_data->job_rank;
        bseq1_t *seqs =  my_data->seqs_thr;
        //MPI_File mpifh = my_data->fh_out;
        int start_index = (my_data->total_reads / my_data->total_thread) * my_data->thread_id;
        int end_index = 0;
        if (my_data->thread_id < my_data->total_thread)
                end_index = (my_data->total_reads / my_data->total_thread) * (my_data->thread_id + 1) - 1;
        else
                end_index = my_data->total_reads;
        int n = 0;
        size_t localsize = 0;
        for (n = start_index; n < end_index; n++) {
                seqs[n].l_seq = strlen(seqs[n].sam);
                localsize += seqs[n].l_seq;
        }
        assert(localsize <= INT_MAX);
        char *buffer_out = malloc((localsize + 1)*sizeof(char));
	assert(buffer_out != NULL);
	buffer_out[localsize] = 0;
        char *p = buffer_out;
        for (n = start_index; n < end_index; n++) {
                memmove(p, seqs[n].sam, seqs[n].l_seq);
                p += seqs[n].l_seq;
        }
        my_data->compressed_buffer_thread = malloc((strlen(buffer_out)) * sizeof(uint8_t));
        uint8_t *p2 = my_data->compressed_buffer_thread;
        size_t compressed_size =0;
        BGZF *fp;
        fp = calloc(1, sizeof(BGZF));
        int block_length = MAX_BLOCK_SIZE;
        int bytes_written;
        int length = strlen(buffer_out);
        fp->open_mode = 'w';
        fp->uncompressed_block_size = MAX_BLOCK_SIZE;
        fp->uncompressed_block = malloc(MAX_BLOCK_SIZE);
        fp->compressed_block_size = MAX_BLOCK_SIZE;
        fp->compressed_block = malloc(MAX_BLOCK_SIZE);
        fp->cache_size = 0;
        fp->cache = kh_init(cache);
        fp->block_address = 0;
        fp->block_offset = 0;
        fp->block_length = 0;
        fp->compress_level = compression_level < 0 ? Z_DEFAULT_COMPRESSION : compression_level;
        if (fp->compress_level > 9) {
                fp->compress_level = Z_DEFAULT_COMPRESSION;
        }

        const bgzf_byte_t *input = (void *)buffer_out;

        if (fp->uncompressed_block == NULL) {
                fp->uncompressed_block = malloc(fp->uncompressed_block_size);
        }
        input = (void *)buffer_out;
        block_length = fp->uncompressed_block_size;
        bytes_written = 0;

        while (bytes_written < length) {
                int copy_length = bgzf_min(block_length - fp->block_offset, length - bytes_written);
                bgzf_byte_t *buffer = fp->uncompressed_block;
                memcpy(buffer + fp->block_offset, input, copy_length);
                fp->block_offset += copy_length;
                input += copy_length;
                bytes_written += copy_length;

                while (fp->block_offset > 0) {
                        int block_length;
                        block_length = deflate_block(fp, fp->block_offset);

                        memcpy(p2 + compressed_size, fp->compressed_block, block_length);
                        compressed_size += block_length;
                        fp->block_address += block_length;
                }
        }

        free(fp->uncompressed_block);
        free(fp->compressed_block);
        my_data->thr_comp_sz = compressed_size;
        kh_destroy(cache, fp->cache);
        free(buffer_out);
	return 0;
}

void *compress_thread_by_chr(void *threadarg){

        struct thread_data_compress_by_chr *my_data;
        my_data = (struct thread_data_compress_by_chr *) threadarg;
        int compression_level = my_data->comp_level;
        //int rank_num = my_data->job_rank;
	bwaidx_t *indix = my_data->indix_thr;
	int total_thread = my_data->total_thread;
	size_t total_sam_line = my_data->total_sam_line;
	//int comp_level = my_data->comp_level;
        char **start_addr = my_data->start_addr;
        int *line_size_to_cpy = my_data->line_size_to_cpy;
        int *sam_buff_dest = my_data->sam_buff_dest;
        int incrmnt = my_data->incrmnt;
	int *add_in_disc = my_data->add_in_disc;
	MPI_File *fh_out = my_data->fh_out;
	MPI_Status status;
	int count;
	int res;
	//double bef, aft;
	int nbchr = indix->bns->n_seqs + incrmnt;
	size_t start_index = (total_sam_line / total_thread) * my_data->thread_id;
        size_t end_index = my_data->thread_id == total_thread - 1
                ? total_sam_line
                : (total_sam_line / total_thread) * (my_data->thread_id + 1);
        int n = 0;
	size_t *chr_buff_size = calloc( indix->bns->n_seqs + incrmnt, sizeof(size_t));
	for (size_t line = start_index; line < end_index; line++){
		chr_buff_size[sam_buff_dest[line]] += line_size_to_cpy[line];
		if ( add_in_disc[line] ) chr_buff_size[nbchr -2] += line_size_to_cpy[line];
	}
	char *buffer_out_vec[indix->bns->n_seqs + incrmnt];
	for (n = 0; n < (indix->bns->n_seqs + incrmnt); n++) {
                 assert(chr_buff_size[n] <= INT_MAX);
                 if (chr_buff_size[n]){
                           buffer_out_vec[n] = calloc( chr_buff_size[n] + 1, sizeof(char));
                           assert(buffer_out_vec[n] != NULL);
                           buffer_out_vec[n][chr_buff_size[n]] = '\0';
                 }
        }
        size_t *actual_size = calloc(nbchr, sizeof(size_t));
        char *p_temp2;
        //int u = 0;
        for (size_t line = start_index; line < end_index; line++) {

  		p_temp2 = buffer_out_vec[sam_buff_dest[line]] + actual_size[sam_buff_dest[line]];
                memmove(p_temp2, start_addr[line], line_size_to_cpy[line]);
                actual_size[sam_buff_dest[line]] += line_size_to_cpy[line];
                if ( add_in_disc[line] ){
			
                      	p_temp2 = buffer_out_vec[nbchr - 2 ] + actual_size[nbchr - 2 ];
                      	memmove(p_temp2, start_addr[line], line_size_to_cpy[line]);
                      	actual_size[nbchr -2] += line_size_to_cpy[line];
                }
        }
	free(actual_size);
	
	for (n = 0; n < (indix->bns->n_seqs + incrmnt); n++) {

		if (chr_buff_size[n]){

        		char *buffer_out = buffer_out_vec[n];
        		uint8_t *compressed_buff = NULL;
        		size_t compressed_size =0;
        		BGZF *fp;
        		fp = calloc(1, sizeof(BGZF));
        		int block_length = MAX_BLOCK_SIZE;
        		int bytes_written;
        		int length = strlen(buffer_out);
        		fp->open_mode = 'w';
        		fp->uncompressed_block_size = MAX_BLOCK_SIZE;
        		fp->uncompressed_block = malloc(MAX_BLOCK_SIZE);
        		fp->compressed_block_size = MAX_BLOCK_SIZE;
        		fp->compressed_block = malloc(MAX_BLOCK_SIZE);
        		fp->cache_size = 0;
        		fp->cache = kh_init(cache);
        		fp->block_address = 0;
        		fp->block_offset = 0;
        		fp->block_length = 0;
        		fp->compress_level = compression_level < 0 ? Z_DEFAULT_COMPRESSION : compression_level;
        		if (fp->compress_level > 9) {
                		fp->compress_level = Z_DEFAULT_COMPRESSION;
        		}

	        	const bgzf_byte_t *input = (void *)buffer_out;

        		if (fp->uncompressed_block == NULL) {
                		fp->uncompressed_block = malloc(fp->uncompressed_block_size);
        		}
        		input = (void *)buffer_out;
        		block_length = fp->uncompressed_block_size;
        		bytes_written = 0;

        		while (bytes_written < length) {
                		int copy_length = bgzf_min(block_length - fp->block_offset, length - bytes_written);
                		bgzf_byte_t *buffer = fp->uncompressed_block;
                		memcpy(buffer + fp->block_offset, input, copy_length);
                		fp->block_offset += copy_length;
                		input += copy_length;
                		bytes_written += copy_length;

                		while (fp->block_offset > 0) {
                        		int block_length;
                        		block_length = deflate_block(fp, fp->block_offset);
                        		assert(block_length > 0);
                        		uint8_t *grown = realloc(compressed_buff, compressed_size + (size_t)block_length);
                        		assert(grown != NULL);
                        		compressed_buff = grown;
                        		memcpy(compressed_buff + compressed_size, fp->compressed_block, block_length);
                        		compressed_size += block_length;
                        		fp->block_address += block_length;
                		}
        		}
		
			size_t compSize = compressed_size;
                	//bef = MPI_Wtime();
                	res = MPI_File_write_shared(fh_out[n], compressed_buff, compSize, MPI_BYTE, &status);
                	assert(res == MPI_SUCCESS);
                	res = MPI_Get_count(&status, MPI_BYTE, &count);
                	assert(res == MPI_SUCCESS);
                	assert(count == (int)compSize);

 	       		free(fp->uncompressed_block);
        		free(fp->compressed_block);
			free(buffer_out_vec[n]);        	
        		kh_destroy(cache, fp->cache);
			free(fp);
        		free(compressed_buff);
		}
	}
	free(chr_buff_size);
	//free(buffer_out_vec);
	return 0;
}


void *write_sam_thread_by_chr_single(void *threadarg){

	struct thread_data_compress_by_chr_single *my_data;
        my_data = (struct thread_data_compress_by_chr_single *) threadarg;
        //int compression_level = my_data->comp_level;
        //int rank_num = my_data->job_rank;
        bwaidx_t *indix = my_data->indix_thr;
        int total_thread = my_data->total_thread;
        size_t total_sam_line = my_data->total_sam_line;
        //int comp_level = my_data->comp_level;
        char **start_addr = my_data->start_addr;
        int *line_size_to_cpy = my_data->line_size_to_cpy;
        int *sam_buff_dest = my_data->sam_buff_dest;
        int incrmnt = my_data->incrmnt;
        MPI_File *fh_out = my_data->fh_out;
        MPI_Status status;
        int count;
        int res;
        //double bef, aft;
        int nbchr = indix->bns->n_seqs + incrmnt;
        size_t start_index = (total_sam_line / total_thread) * my_data->thread_id;
        size_t end_index = my_data->thread_id == total_thread - 1
                ? total_sam_line
                : (total_sam_line / total_thread) * (my_data->thread_id + 1);
        int n = 0;
        size_t *chr_buff_size = calloc( indix->bns->n_seqs + incrmnt, sizeof(size_t));
        for (size_t line = start_index; line < end_index; line++){
                chr_buff_size[sam_buff_dest[line]] += line_size_to_cpy[line];
        }
        char *buffer_out_vec[indix->bns->n_seqs + incrmnt];
        for (n = 0; n < (indix->bns->n_seqs + incrmnt); n++) {
                 assert(chr_buff_size[n] <= INT_MAX);
                 if (chr_buff_size[n]){
                           buffer_out_vec[n] = calloc( chr_buff_size[n] + 1, sizeof(char));
                           assert(buffer_out_vec[n] != NULL);
                           buffer_out_vec[n][chr_buff_size[n]] = '\0';
                 }
        }
        size_t *actual_size = calloc(nbchr, sizeof(size_t));
        char *p_temp2;
        //int u = 0;
        for (size_t line = start_index; line < end_index; line++) {

                p_temp2 = buffer_out_vec[sam_buff_dest[line]] + actual_size[sam_buff_dest[line]];
                memmove(p_temp2, start_addr[line], line_size_to_cpy[line]);
                actual_size[sam_buff_dest[line]] += line_size_to_cpy[line];
        }
        free(actual_size);

	for (n = 0; n < (indix->bns->n_seqs + incrmnt); n++) {
                if (chr_buff_size[n]){
			res = MPI_File_write_shared(fh_out[n], buffer_out_vec[n], chr_buff_size[n], MPI_CHAR, &status);
                        assert(res == MPI_SUCCESS);
                        res = MPI_Get_count(&status, MPI_CHAR, &count);
                        assert(res == MPI_SUCCESS);
                        assert(count == (int)chr_buff_size[n]);
                        free(buffer_out_vec[n]);
                        chr_buff_size[n] = 0;
		}
	}
	free(chr_buff_size);
	return 0;
}




void *compress_thread_by_chr_single(void *threadarg){

        struct thread_data_compress_by_chr_single *my_data;
        my_data = (struct thread_data_compress_by_chr_single *) threadarg;
        int compression_level = my_data->comp_level;
        //int rank_num = my_data->job_rank;
        bwaidx_t *indix = my_data->indix_thr;
        int total_thread = my_data->total_thread;
        size_t total_sam_line = my_data->total_sam_line;
        //int comp_level = my_data->comp_level;
        char **start_addr = my_data->start_addr;
        int *line_size_to_cpy = my_data->line_size_to_cpy;
        int *sam_buff_dest = my_data->sam_buff_dest;
        int incrmnt = my_data->incrmnt;
        MPI_File *fh_out = my_data->fh_out;
        MPI_Status status;
        int count;
        int res;
        //double bef, aft;
        int nbchr = indix->bns->n_seqs + incrmnt;
        size_t start_index = (total_sam_line / total_thread) * my_data->thread_id;
        size_t end_index = my_data->thread_id == total_thread - 1
                ? total_sam_line
                : (total_sam_line / total_thread) * (my_data->thread_id + 1);
        int n = 0;
        size_t *chr_buff_size = calloc( indix->bns->n_seqs + incrmnt, sizeof(size_t));
        for (size_t line = start_index; line < end_index; line++){
                chr_buff_size[sam_buff_dest[line]] += line_size_to_cpy[line];
        }
        char *buffer_out_vec[indix->bns->n_seqs + incrmnt];
        for (n = 0; n < (indix->bns->n_seqs + incrmnt); n++) {
                 assert(chr_buff_size[n] <= INT_MAX);
                 if (chr_buff_size[n]){
                           buffer_out_vec[n] = calloc( chr_buff_size[n] + 1, sizeof(char));
                           assert(buffer_out_vec[n] != NULL);
                           buffer_out_vec[n][chr_buff_size[n]] = '\0';
                 }
        }
        size_t *actual_size = calloc(nbchr, sizeof(size_t));
        char *p_temp2;
        //int u = 0;
        for (size_t line = start_index; line < end_index; line++) {

                p_temp2 = buffer_out_vec[sam_buff_dest[line]] + actual_size[sam_buff_dest[line]];
                memmove(p_temp2, start_addr[line], line_size_to_cpy[line]);
                actual_size[sam_buff_dest[line]] += line_size_to_cpy[line];
        }
        free(actual_size);

        for (n = 0; n < (indix->bns->n_seqs + incrmnt); n++) {

                if (chr_buff_size[n]){

                        char *buffer_out = buffer_out_vec[n];
                        uint8_t *compressed_buff = NULL;
                        size_t compressed_size =0;
                        BGZF *fp;
                        fp = calloc(1, sizeof(BGZF));
                        int block_length = MAX_BLOCK_SIZE;
                        int bytes_written;
                        int length = strlen(buffer_out);
                        fp->open_mode = 'w';
                        fp->uncompressed_block_size = MAX_BLOCK_SIZE;
                        fp->uncompressed_block = malloc(MAX_BLOCK_SIZE);
                        fp->compressed_block_size = MAX_BLOCK_SIZE;
                        fp->compressed_block = malloc(MAX_BLOCK_SIZE);
                        fp->cache_size = 0;
                        fp->cache = kh_init(cache);
                        fp->block_address = 0;
                        fp->block_offset = 0;
                        fp->block_length = 0;
                        fp->compress_level = compression_level < 0 ? Z_DEFAULT_COMPRESSION : compression_level;
                        if (fp->compress_level > 9) {
                                fp->compress_level = Z_DEFAULT_COMPRESSION;
                        }

                        const bgzf_byte_t *input = (void *)buffer_out;

                        if (fp->uncompressed_block == NULL) {
                                fp->uncompressed_block = malloc(fp->uncompressed_block_size);
                        }
                        input = (void *)buffer_out;
                        block_length = fp->uncompressed_block_size;
                        bytes_written = 0;

                        while (bytes_written < length) {
                                int copy_length = bgzf_min(block_length - fp->block_offset, length - bytes_written);
                                bgzf_byte_t *buffer = fp->uncompressed_block;
                                memcpy(buffer + fp->block_offset, input, copy_length);
                                fp->block_offset += copy_length;
                                input += copy_length;
                                bytes_written += copy_length;

                                while (fp->block_offset > 0) {
                                        int block_length;
                                        block_length = deflate_block(fp, fp->block_offset);
                                        assert(block_length > 0);
                                        uint8_t *grown = realloc(compressed_buff, compressed_size + (size_t)block_length);
                                        assert(grown != NULL);
                                        compressed_buff = grown;
                                        memcpy(compressed_buff + compressed_size, fp->compressed_block, block_length);
                                        compressed_size += block_length;
                                        fp->block_address += block_length;
                                }
                        }

                        size_t compSize = compressed_size;
                        //bef = MPI_Wtime();
                        res = MPI_File_write_shared(fh_out[n], compressed_buff, compSize, MPI_BYTE, &status);
                        assert(res == MPI_SUCCESS);
                        res = MPI_Get_count(&status, MPI_BYTE, &count);
                        assert(res == MPI_SUCCESS);
                        assert(count == (int)compSize);

                        free(fp->uncompressed_block);
                        free(fp->compressed_block);
                        free(buffer_out_vec[n]);
                        kh_destroy(cache, fp->cache);
			free(fp);
                        free(compressed_buff);
                }
        }
        free(chr_buff_size);
        //free(buffer_out_vec);
	return 0;
}
 

int getChr(char *str, char *chrNames[], int nbchr, char *tmp_chr) {
    int i = 0, found = 0, size;
    char *str1 = str, *str2;

    str2 = str1 + 1;

    for (; *str2 != '\t'; str2++);

    size = strlen(str1) - strlen(str2);
    assert(size != 0);

    for (i = 0; i < size; i++) {
        tmp_chr[i] = str1[i + 1];
    }

    tmp_chr[size - 1] = '\0';
    assert(strlen(tmp_chr) != 0);
  
    for (i = 0, found = 0; i < nbchr && !found; i++) {
        found = !strcmp(tmp_chr, chrNames[i]);
    }

    return i - 1;
}

void create_sam_header_by_chr_file(char *file_out[], 
		bwaidx_t *indix, int *count, char *hdr_line, char *rg_line, char *pg_line, int rank_num)
{

        //MPI resources
        MPI_File fh_out[(*indix).bns->n_seqs];
        MPI_Status status;
        //non MPI related resources
        int i;
        int res;
        //the rank 0 takes care of that task
        if (rank_num == 0) {
             int s, len;
             char *buff;
	     struct stat stat_file_out;

	     // Remove sam files if already exists 	
             for (s = 0; s < (*indix).bns->n_seqs; ++s) {		
             	
		if ( stat(file_out[s], &stat_file_out)  != -1 ) {
        		res = MPI_File_delete(file_out[s], MPI_INFO_NULL);
                        assert(res == MPI_SUCCESS);
                }
		res = MPI_File_open(MPI_COMM_SELF, file_out[s], MPI_MODE_CREATE|MPI_MODE_WRONLY, MPI_INFO_NULL, &fh_out[s]);
             	assert(res == MPI_SUCCESS);
	     }

	      for (i = 0; i < (*indix).bns->n_seqs; ++i) {	
             		// Add reference sequence lines 
             		for (s = 0; s < (*indix).bns->n_seqs; ++s) {
             			len = asprintf(&buff, "@SQ\tSN:%s\tLN:%d\n", (*indix).bns->anns[s].name, (*indix).bns->anns[s].len);
                		res = MPI_File_write(fh_out[i], buff, len, MPI_CHAR, &status);
                		assert(res == MPI_SUCCESS);
                		res = MPI_Get_count(&status, MPI_CHAR, count);
                		assert(res == MPI_SUCCESS);
                		assert(*count == len);
                		free(buff);
              		}
	      		// Add header lines 
 	      		if (hdr_line != NULL) {
              			len = asprintf(&buff, "%s\n", hdr_line);
                		res = MPI_File_write(fh_out[i], buff, len, MPI_CHAR, &status);
                		assert(res == MPI_SUCCESS);
                		res = MPI_Get_count(&status, MPI_CHAR, count);
                		assert(res == MPI_SUCCESS);
                		assert(*count == len);
                		free(buff);
               		}
       	       		if (rg_line != NULL) {
               			len = asprintf(&buff, "%s\n", rg_line);
                        	res = MPI_File_write(fh_out[i], buff, len, MPI_CHAR, &status);
                        	assert(res == MPI_SUCCESS);
                        	res = MPI_Get_count(&status, MPI_CHAR, count);
                        	assert(res == MPI_SUCCESS);
                        	assert(*count == len);
                        	free(buff);
				}
			if (pg_line != NULL) {
                        	len = asprintf(&buff, "%s\n", pg_line);
                        	res = MPI_File_write(fh_out[i], buff, len, MPI_CHAR, &status);
                        	assert(res == MPI_SUCCESS);
                        	res = MPI_Get_count(&status, MPI_CHAR, count);
                        	assert(res == MPI_SUCCESS);
                        	assert(*count == len);
                        	free(buff);
                        	res = MPI_File_close(&fh_out[i]);
                        	assert(res == MPI_SUCCESS);
                        }
                }

        }

        //bef = MPI_Wtime();
        res = MPI_Barrier(MPI_COMM_WORLD);
        assert(res == MPI_SUCCESS);
        //aft = MPI_Wtime();
        //xfprintf(stderr, "%s: synched processes (%.02f)\n", __func__, aft - bef);
}
/*
void compute_buffer_size_thr(void *thread_arg){

    struct struct_data_thread *my_data;
    my_data = (struct struct_data_thread *) thread_arg;
    int i = 0;
    for (i = my_data->begin_index; i < my_data->end_index; i++){
        my_data->seqs_thr[i].l_seq = strlen(my_data->seqs_thr[i].sam);
        my_data->size_thr += my_data->seqs_thr[i].l_seq;
    }
}

void copy_buffer_write_thr(void *thread_arg){
    struct struct_data_thread *my_data;
    my_data = (struct struct_data_thread *) thread_arg;

    //fprintf(stderr, "in copy_buffer_write_thr offset = %zu \n", my_data->offset_write);

    my_data->buffer_out = malloc( my_data->size_thr + 1);
    assert(my_data->buffer_out);
    my_data->buffer_out[my_data->size_thr] = '0';
    //char *p = my_data->buffer_out + my_data->offset_write;
    char *p = my_data->buffer_out;
    int i = 0;
    //fprintf(stderr, "in copy_buffer_write_thr offset test 1 buffer_out len = %zu\n", strlen(my_data->buffer_out));
    for (i = my_data->begin_index; i < my_data->end_index; i++){
        assert( strlen(my_data->seqs_thr[i].sam)> 0 );
        //fprintf(stderr, "my_data->seqs_thr[%d].sam = %s \n", i, my_data->seqs_thr[i].sam);        
        memmove(p, my_data->seqs_thr[i].sam, strlen(my_data->seqs_thr[i].sam) * sizeof(char));
        //fprintf(stderr, "after memove  i = %d \n", i);
        p += my_data->seqs_thr[i].l_seq;
        free(my_data->seqs_thr[i].sam);
    }
    //fprintf(stderr, "in copy_buffer_write_thr \n");
    ssize_t res = pwrite(my_data->file_desc, my_data->buffer_out, my_data->size_thr, 0);
    assert(res == my_data->size_thr);
    free(my_data->buffer_out);
}
*/
void *pread_fastq_chunck(void *thread_arg ){

    struct struct_pread_fastq *my_data;
    my_data = (struct struct_pread_fastq *) thread_arg;


    int num_thread      = my_data->total_thread;
    int thread_id       = my_data->thread_id;
    size_t begin_offset = my_data->offset;
    char* buffer        = my_data->buffer;
    size_t total_size   = my_data->size;
    MPI_File fd        = my_data->fd;
    MPI_Status status;
    int res, count;

    if (num_thread <= 0 || thread_id < 0 || thread_id >= num_thread) {
        fprintf(stderr, "invalid FASTQ read thread partition\n");
        MPI_Abort(MPI_COMM_WORLD, 1);
    }
    size_t quotient = total_size / (size_t)num_thread;
    size_t remainder = total_size % (size_t)num_thread;
    size_t offset_in_buffer = (size_t)thread_id * quotient +
                              min((size_t)thread_id, remainder);
    size_t size2read = quotient + ((size_t)thread_id < remainder);
    size_t bytes_read = 0;

    while (bytes_read < size2read) {
        size_t remaining = size2read - bytes_read;
        int batch = remaining > INT_MAX ? INT_MAX : (int)remaining;
        res = MPI_File_read_at(fd, (MPI_Offset)(begin_offset + offset_in_buffer + bytes_read),
                               buffer + offset_in_buffer + bytes_read, batch, MPI_CHAR, &status);
        assert(res == MPI_SUCCESS);
        res = MPI_Get_count(&status, MPI_CHAR, &count);
        assert(res == MPI_SUCCESS);
        if (count != batch) {
            fprintf(stderr, "unexpected short FASTQ read\n");
            MPI_Abort(MPI_COMM_WORLD, 1);
        }
        bytes_read += (size_t)count;
    }
    return 0;
}
/*
void *copy_buffer_thr(void *thread_arg){
    struct struct_data_thread *my_data;
    my_data = (struct struct_data_thread *) thread_arg;
    time_t now, later;
    double seconds;

    fprintf(stderr, "IN COPY BUFFER THREAD :::: thread_id =  %d \n",  my_data->thread_id);
    int i = 0;
    for (i = my_data->begin_index; i < my_data->end_index; i++){
        my_data->seqs_thr[i].l_seq = strlen(my_data->seqs_thr[i].sam);
        my_data->size_thr += my_data->seqs_thr[i].l_seq;
    }

    my_data->buffer_out = malloc( my_data->size_thr + 1);
    assert(my_data->buffer_out);
    my_data->buffer_out[my_data->size_thr]=0;
    char *p = my_data->buffer_out;
    MPI_Status status;
    for (i = my_data->begin_index; i < my_data->end_index; i++){
        memmove(p, my_data->seqs_thr[i].sam, strlen(my_data->seqs_thr[i].sam) * sizeof(char));
        p += my_data->seqs_thr[i].l_seq;
    }
    my_data->size_thr = strlen(my_data->buffer_out);
    pthread_mutex_lock(&lock);
    total_buffer_to_write_per_rank +=1;
    pthread_mutex_unlock(&lock);
    pthread_exit(0);
}

void *write_sam_mt(void *thread_arg){

    struct struct_data_thread *my_data;
    my_data = (struct struct_data_thread *) thread_arg;
    int res;
    int count;
    clock_t now, later;
    double seconds;
    MPI_Status status;
    int id;
    int core_id;
    fprintf(stderr, "IN WRITE SAM MT :::: thread_id =  %d ::: alignment_finish = %d \n", my_data->thread_id ,alignment_finish);                                                
    
    while (!alignment_finish){

          while (  size_queue(queue) > 0){
            
            size_t written = 0;
            char *buffer_out = NULL ;
            MPI_Request req;
            pthread_mutex_lock(&lock);
            buffer_out=pop_queue(queue);
            assert(buffer_out);
            pthread_mutex_unlock(&lock);
             
            size_t size = strlen(buffer_out);
            MPI_Status status; 
        
            
            fprintf(stderr, "IN WRITE SAM MT :::: thread_id =  %d ::: size queue = %d  ::::write_sam_mt size_to write = %zu \n",  my_data->thread_id, size_queue(queue) ,size);
            clock_t begin = clock();
	    res = MPI_File_write_shared(my_data->file_desc, buffer_out, size, MPI_CHAR, &status);
            assert(res == MPI_SUCCESS);
            res = MPI_Get_count(&status, MPI_BYTE, (int *)&written);
            assert(res == MPI_SUCCESS);
            assert(written == (int)size);
            free(buffer_out); 
            clock_t end = clock();
            unsigned long millis = (end -  begin) / CLOCKS_PER_SEC;
	    total_buffer_written_per_rank += 1;
            fprintf(stderr, "IN WRITE SAM MT ::: Thread ID = %d  : buffer to write = %d :::: buffer written = %d in %ld s\n", my_data->thread_id, total_buffer_to_write_per_rank, total_buffer_written_per_rank ,millis );
 
            
        }
        usleep(2000);
    }

    pthread_exit(0);

}
*/

/*
void *write_sam_mt(void *thread_arg){

    struct struct_data_thread *my_data;
    my_data = (struct struct_data_thread *) thread_arg;
    int i = 0;
    int j = 0;
    int count;
    MPI_Status status;
    size_t total_to_wrt = 0;
    size_t *l_seq = malloc((my_data->end_index - my_data->begin_index + 1)*sizeof(size_t));

    for (i = my_data->begin_index; i < my_data->end_index; i++)  {
        l_seq[j]= strlen(my_data->seqs_thr[i].sam);
        total_to_wrt += l_seq[j];
        j++;
    }    
    char *buffer_out = malloc( total_to_wrt + 1);
    buffer_out[total_to_wrt] = '0';
    char *p = buffer_out;
    j = 0;
    for (i = my_data->begin_index; i < my_data->end_index; i++){
   
        memmove(p, my_data->seqs_thr[i].sam, l_seq[j] * sizeof(char));
        p += l_seq[j];
        j++;
        free(my_data->seqs_thr[i].sam);
    }
 
    int res = MPI_File_write_shared(my_data->file_desc, buffer_out, total_to_wrt, MPI_CHAR, &status);
    assert(res == MPI_SUCCESS);
    res = MPI_Get_count(&status, MPI_CHAR, &count);
    assert(res == MPI_SUCCESS);
    assert(count == (int)total_to_wrt);

    free(buffer_out);   
    free(l_seq);

}

void *compress_and_write_bgzf_thread(void *threadarg){

        struct thread_data_compress *my_data;
        my_data = (struct thread_data_compress *) threadarg;
        int compression_level = my_data->comp_level;
        int rank_num = my_data->job_rank;
        int res = 0;
        int count = 0;
        MPI_Status status;
        bseq1_t *seqs =  my_data->seqs_thr;
        MPI_File mpifh = my_data->fh_out;
        int start_index = (my_data->total_reads / my_data->total_thread) * my_data->thread_id;
        int end_index = 0;
        if (my_data->thread_id < my_data->total_thread)
                end_index = (my_data->total_reads / my_data->total_thread) * (my_data->thread_id + 1) - 1;
        else
                end_index = my_data->total_reads;
}
*/        
void *compress_and_write_bgzf_thread(void *threadarg){
        struct thread_data_compress *my_data = (struct thread_data_compress *)threadarg;
        size_t total = my_data->total_reads;
        size_t threads = my_data->total_thread;
        size_t start = (total / threads) * my_data->thread_id;
        size_t end = my_data->thread_id == my_data->total_thread - 1
                ? total : (total / threads) * (my_data->thread_id + 1);
        BGZF fp = {0};
        uint8_t *compressed = NULL;
        size_t compressed_size = 0;

        fp.open_mode = 'w';
        fp.uncompressed_block_size = MAX_BLOCK_SIZE;
        fp.compressed_block_size = MAX_BLOCK_SIZE;
        fp.uncompressed_block = malloc(MAX_BLOCK_SIZE);
        fp.compressed_block = malloc(MAX_BLOCK_SIZE);
        fp.compress_level = my_data->comp_level < 0 || my_data->comp_level > 9
                ? Z_DEFAULT_COMPRESSION : my_data->comp_level;
        if (!fp.uncompressed_block || !fp.compressed_block) {
                fprintf(stderr, "Failed to allocate BGZF buffers\n");
                MPI_Abort(MPI_COMM_WORLD, 1);
        }

        for (size_t n = start; n <= end; n++) {
                const char *input = n < end ? my_data->seqs_thr[n].sam : NULL;
                size_t remaining = input ? strlen(input) : 0;
                while (remaining > 0 || (n == end && fp.block_offset > 0)) {
                        size_t available = MAX_BLOCK_SIZE - fp.block_offset;
                        size_t copy_length = remaining < available ? remaining : available;
                        if (copy_length) {
                                memcpy((uint8_t *)fp.uncompressed_block + fp.block_offset, input, copy_length);
                                fp.block_offset += copy_length;
                                input += copy_length;
                                remaining -= copy_length;
                        }
                        if (fp.block_offset == MAX_BLOCK_SIZE || (n == end && fp.block_offset > 0)) {
                                int block_length = deflate_block(&fp, fp.block_offset);
                                if (block_length <= 0 || compressed_size > (size_t)INT_MAX - (size_t)block_length) {
                                        fprintf(stderr, "Failed to compress BGZF data or output exceeds MPI count limit\n");
                                        MPI_Abort(MPI_COMM_WORLD, 1);
                                }
                                uint8_t *grown = realloc(compressed, compressed_size + (size_t)block_length);
                                if (!grown) {
                                        fprintf(stderr, "Failed to allocate compressed BGZF buffer\n");
                                        MPI_Abort(MPI_COMM_WORLD, 1);
                                }
                                compressed = grown;
                                memcpy(compressed + compressed_size, fp.compressed_block, block_length);
                                compressed_size += block_length;
                        }
                }
        }

        if (compressed_size) {
                MPI_Status status;
                int count;
                int res = MPI_File_write_shared(my_data->fh_out, compressed, (int)compressed_size, MPI_BYTE, &status);
                assert(res == MPI_SUCCESS);
                res = MPI_Get_count(&status, MPI_BYTE, &count);
                assert(res == MPI_SUCCESS);
                assert(count == (int)compressed_size);
        }
        my_data->thr_comp_sz = compressed_size;
        free(fp.uncompressed_block);
        free(fp.compressed_block);
        free(compressed);
        return 0;
}

void *compress_and_write_bam_thread(void *threadarg){

        struct thread_data_compress *my_data;
        my_data = (struct thread_data_compress *) threadarg;
        int compression_level = my_data->comp_level;
        //int rank_num = my_data->job_rank;
        int res = 0;
        int count = 0;
        MPI_Status status;
        bseq1_t *seqs =  my_data->seqs_thr;
        MPI_File mpifh = my_data->fh_out;
        int start_index = (my_data->total_reads / my_data->total_thread) * my_data->thread_id;
        int end_index = 0;
        if (my_data->thread_id < my_data->total_thread)
                end_index = (my_data->total_reads / my_data->total_thread) * (my_data->thread_id + 1) - 1;
        else
                end_index = my_data->total_reads;
        int n = 0;
        size_t localsize = 0;
        for (n = start_index; n < end_index; n++) {
                seqs[n].l_seq = strlen(seqs[n].sam);
                localsize += seqs[n].l_seq;
        }
        assert(localsize <= INT_MAX);
        char *buffer_out = malloc((localsize + 1)*sizeof(char));
        assert(buffer_out != NULL);
        buffer_out[localsize] = 0;
        char *p = buffer_out;
        for (n = start_index; n < end_index; n++) {
                memmove(p, seqs[n].sam, seqs[n].l_seq);
                p += seqs[n].l_seq;
        }

        uint8_t *p2 = (uint8_t *)buffer_out;
        size_t compressed_size =0;
        BGZF *fp;
        fp = calloc(1, sizeof(BGZF));
        int block_length = MAX_BLOCK_SIZE;
        int bytes_written;
        int length = strlen(buffer_out);
        fp->open_mode = 'w';
        fp->uncompressed_block_size = MAX_BLOCK_SIZE;
        fp->uncompressed_block = malloc(MAX_BLOCK_SIZE);
        fp->compressed_block_size = MAX_BLOCK_SIZE;
        fp->compressed_block = malloc(MAX_BLOCK_SIZE);
        fp->cache_size = 0;
        fp->cache = kh_init(cache);
        fp->block_address = 0;
        fp->block_offset = 0;
        fp->block_length = 0;
        fp->compress_level = compression_level < 0 ? Z_DEFAULT_COMPRESSION : compression_level;
        if (fp->compress_level > 9) {
                fp->compress_level = Z_DEFAULT_COMPRESSION;
        }

        const bgzf_byte_t *input = (void *)buffer_out;

        if (fp->uncompressed_block == NULL) {
                fp->uncompressed_block = malloc(fp->uncompressed_block_size);
        }
        input = (void *)buffer_out;
        block_length = fp->uncompressed_block_size;
        bytes_written = 0;

        while (bytes_written < length) {
                int copy_length = bgzf_min(block_length - fp->block_offset, length - bytes_written);
                bgzf_byte_t *buffer = fp->uncompressed_block;
                memcpy(buffer + fp->block_offset, input, copy_length);
                fp->block_offset += copy_length;
                input += copy_length;
                bytes_written += copy_length;

                while (fp->block_offset > 0) {
                        int block_length;
                        block_length = deflate_block(fp, fp->block_offset);

                        memcpy(p2 + compressed_size, fp->compressed_block, block_length);
                        compressed_size += block_length;
                        fp->block_address += block_length;
                }
        }

        size_t compSize = compressed_size;
        res = MPI_File_write_shared(mpifh, buffer_out, compSize, MPI_BYTE, &status);
        assert(res == MPI_SUCCESS);
        res = MPI_Get_count(&status, MPI_BYTE, &count);
        assert(res == MPI_SUCCESS);
        assert(count == (int)compSize);

        free(fp->uncompressed_block);
        free(fp->compressed_block);
        my_data->thr_comp_sz = compressed_size;
        kh_destroy(cache, fp->cache);
        free(buffer_out);
	return 0;
}






/*
void find_reads_size_and_offsets_mt(void *thread_arg){


    struct struct_data_thread_1 *my_data;
    my_data = (struct struct_data_thread_1 *) thread_arg;

    size_t offset_in_file           = my_data->offset_in_file_mt;
    size_t siz2read                 = my_data->size2read_mt;
    char   *file_to_read            = my_data->file_r1_mt;
    size_t *p_local_num_reads       = my_data->local_num_reads_mt;
    size_t *p_total_num_reads       = my_data->total_num_reads_mt;
    size_t **local_read_offsets     = my_data->local_read_offsets_mt;
    int    **local_read_size        = my_data->local_read_size_mt;
    size_t **local_read_bytes       = my_data->local_read_bytes_mt;
    int    proc_num                 = my_data->proc_num_mt;
    int    rank_num                 = my_data->rank_num_mt;
    int    thread_num               = my_data->thread_num_mt;


    //fprintf(stderr, "in find_reads_size_and_offsets_mt thread %d file =%s  \n", thread_num, file_to_read);
    //fprintf(stderr, "in find_reads_size_and_offsets_mt thread %d size2read =%zu  \n", thread_num, siz2read);
    //fprintf(stderr, "in find_reads_size_and_offsets_mt thread %d offset =%zu  \n", thread_num, offset_in_file);
    //fprintf(stderr, "in find_reads_size_and_offsets_mt rank %d thread %d step 0 \n", rank_num, thread_num);

    MPI_File  mpi_fd;
    int fd;
    int res;
    //res = MPI_File_open(MPI_COMM_WORLD, file_to_read, MPI_MODE_RDONLY, MPI_INFO_NULL, &mpi_fd);
    //assert(res==MPI_SUCCESS);
    fd = open(file_to_read, O_RDONLY);
    //fprintf(stderr, "in find_reads_size_and_offsets_mt rank %d thread %d step 1 \n", rank_num, thread_num);


    char *buffer_r;
    char *b, *r, *t, *e;
    size_t offset_end_buff;
    size_t pos_in_vect = 0;
    size_t lines = 0;
    size_t total_parsing = 0;
    size_t g=0;

    MPI_Datatype arraytype;
    MPI_Datatype arraytype0;
    MPI_Datatype arraytype_r1;
    MPI_Datatype arraytype_r2;

    *p_total_num_reads = 0;
    size_t read_buffer_sz = 0;
    if ( siz2read < DEFAULT_INBUF_SIZE ) read_buffer_sz = siz2read;
    else read_buffer_sz = DEFAULT_INBUF_SIZE;

     while (1){

        buffer_r = malloc(read_buffer_sz + 1);
        assert( buffer_r != NULL );
        buffer_r[read_buffer_sz] = '0';

        ssize_t res = pread(fd, buffer_r, read_buffer_sz, offset_in_file);
        assert( read_buffer_sz == res );
        //res = MPI_File_read_at(mpi_fd, (MPI_Offset)offset_in_file, buffer_r, read_buffer_sz, MPI_CHAR, MPI_STATUS_IGNORE);
        //assert(res == MPI_SUCCESS);
        assert(*buffer_r == '@');

        b = buffer_r;
        r = b + read_buffer_sz;

        if ( read_buffer_sz == DEFAULT_INBUF_SIZE){
            while (r-- != b){if (*r == '\n' && *(r+1) == '+') {r--; break;}}
            while (r-- != b){if (*r == '\n') break;}
            while (r-- != b){if (*r == '@') break;}
            r--;
            offset_end_buff = (r - b);
        }
        else
            offset_end_buff = (r - b);


        //fprintf(stderr, "in find_reads_size_and_offsets_mt rank %d thread %d step 2 \n", rank_num, thread_num);


        t = buffer_r ;
        e = buffer_r + offset_end_buff;
        lines = 0;
        while (t++ < e){if (*t == '\n') lines++;}

        *p_local_num_reads =  (lines/4);
        *p_total_num_reads += *p_local_num_reads;
        *local_read_size    = (int *)realloc(*local_read_size, sizeof(int) * (*p_total_num_reads));
        *local_read_offsets = (size_t *)realloc(*local_read_offsets, sizeof(size_t) * (*p_total_num_reads));
        *local_read_bytes   = (size_t *)realloc(*local_read_bytes, sizeof(size_t) * (*p_total_num_reads));

        assert( *local_read_offsets != NULL);
        assert( *local_read_size    != NULL);
        assert( *local_read_bytes   != NULL);

        t = buffer_r;

        int size=0;

        size_t lines2 = 0;
        size_t lines3 = 0;

        t = buffer_r;
        int last_size;
        int done = 0;
        size_t start_read_offset = 0;

        g = offset_in_file;

        int count = 0;

        while (t < e){

            if (lines3 == lines) break;
            assert( *t == '@');

            start_read_offset = g;
            while (*t != '\n'){ t++; g++;}
            t++;g++; lines3++;
            while (*t != '\n'){ size++; t++; g++;}
            t++;g++; lines3++;
            while (*t != '\n'){ t++; g++;}
            t++;g++; lines3++;
            while (*t != '\n'){ t++; g++;}
            lines3++;

 			(*local_read_offsets)[pos_in_vect]  = start_read_offset;
            (*local_read_bytes)[pos_in_vect]    = (g - start_read_offset) + 1;
            assert((*local_read_bytes)[pos_in_vect] != 0);
            (*local_read_size)[pos_in_vect]     = size;
            assert((*local_read_size)[pos_in_vect] != 0);

            size = 0;
            pos_in_vect++;
            t++;g++;

        }

        assert( lines == lines3 );
        total_parsing   += offset_end_buff;
        if (total_parsing == siz2read) {free(buffer_r); break;}
        if ((siz2read - total_parsing) < DEFAULT_INBUF_SIZE)
            read_buffer_sz = siz2read - total_parsing;
        else read_buffer_sz = DEFAULT_INBUF_SIZE;

        offset_in_file  += offset_end_buff + 1;
        free(buffer_r);
    }

    assert(total_parsing == siz2read);
    //MPI_File_close(&mpi_fd);
    close(fd);
}

void copy_local_read_info_mt(void *thread_arg){

    struct struct_data_thread_1 *my_data;
    my_data = (struct struct_data_thread_1 *) thread_arg;

    size_t *p_local_num_reads       = my_data->local_num_reads_mt;
    size_t *p_total_num_reads       = my_data->total_num_reads_mt;
    size_t **local_read_offsets     = my_data->local_read_offsets_mt;
    int    **local_read_size        = my_data->local_read_size_mt;
    size_t **local_read_bytes       = my_data->local_read_bytes_mt;
    int    proc_num                 = my_data->proc_num_mt;
    int    rank_num                 = my_data->rank_num_mt;
    int    thread_num               = my_data->thread_num_mt;



    size_t offset = my_data->previous_read_num;

    //fprintf(stderr, " rank %d thread %d copy %zu reads from %zu \n", rank_num, thread_num, *p_total_num_reads, offset);

    int *p      = my_data->local_read_size + offset;
    memmove(p, *local_read_size, *p_total_num_reads * sizeof(int));

    size_t *p1  = my_data->local_read_offsets + offset;
    memmove(p1, *local_read_offsets, *p_total_num_reads * sizeof(size_t));

    size_t *p2  = my_data->local_read_bytes + offset;
    memmove(p2, *local_read_bytes, *p_total_num_reads * sizeof(size_t));
}
*/
