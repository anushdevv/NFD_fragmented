#include <iostream>
#include <random>
#include <fstream>
#include <string>

using namespace std;

int main(int argc, char **argv)
{
    if (argc < 7) {
        cout << "Not enough arguments!" << endl;
        exit(1);
    }
	unsigned int seed_num = atoi(argv[1]);	
	string out = argv[2];
	int runs = atoi(argv[3]);
	
    int N = atoi(argv[4]);
	int d = atoi(argv[5]);
	int D = d * d;
	
	//construct lattice edgelist
	int **edgelist;
	edgelist = new int*[D];
	
    for (int i = 0; i < D; i+=1) {
        edgelist[i] = new int[4];
    }
	
	//corners
	edgelist[0][0] = 1;
	edgelist[0][1] = d;
	edgelist[0][2] = d-1;
	edgelist[0][3] = d * (d - 1);
	
	edgelist[d - 1][0] = d - 2;
	edgelist[d - 1][1] = 2 * d - 1;
	edgelist[d - 1][2] = d * d - 1;
	edgelist[d - 1][3] = 0;
	
	edgelist[d * (d - 1)][0] = d * (d - 1) + 1;
	edgelist[d * (d - 1)][1] = d * (d - 2);
	edgelist[d * (d - 1)][2] = 0;
	edgelist[d * (d - 1)][3] = d * d - 1;
	
	edgelist[d * d - 1][0] = d * d - 2;
	edgelist[d * d - 1][1] = d * (d - 1) - 1;
	edgelist[d * d - 1][2] = d * (d - 1);
	edgelist[d * d - 1][3] = d - 1;
			
	//edges
	for(int i = 1; i <= d - 2; i+=1) {
		edgelist[i][0] = i + 1;
		edgelist[i][1] = i - 1;
		edgelist[i][2] = i + d;
		edgelist[i][3] = i + d * (d - 1);
	}
	
	for(int i = d * (d - 1) + 1; i <= d * d - 2; i+=1) {
		edgelist[i][0] = i + 1;
		edgelist[i][1] = i - 1;
		edgelist[i][2] = i - d;
		edgelist[i][3] = i - d * (d - 1);
	}
	
	for(int i = d; i <= d * (d - 2); i+=d) {
		edgelist[i][0] = i + 1;
		edgelist[i][1] = i - d;
		edgelist[i][2] = i + d;
		edgelist[i][3] = i + d - 1;
	}
	
	for(int i = 2 * d - 1; i <= d * (d - 1) - 1; i+=d) {
		edgelist[i][0] = i - 1;
		edgelist[i][1] = i - d;
		edgelist[i][2] = i + d;
		edgelist[i][3] = i - d + 1;
	}
	
	//interior
	for(int i =1; i <= d - 2; i+=1) {
		for(int j =1; j <= d - 2; j+=1) {
			edgelist[i + d * j][0] = i + d * j - 1;
			edgelist[i + d * j][1] = i + d * j + 1;
			edgelist[i + d * j][2] = i + d * (j - 1);
			edgelist[i + d * j][3] = i + d * (j + 1);	
		}	
	}
	
    ofstream file;
	file.open(out);
	
	mt19937 generator;
	generator = mt19937(seed_num);
	
    for(int i = 6; i < argc; i+=2) {
		double s = atof(argv[i]);
		double m = atof(argv[i + 1]);
		
		int t_sum[] = {0, 0};
		int fix_sum[] = {0, 0};
		double Fst = 0;
				
        for(int j = 0; j < runs; j+=1) {
			
		    double *x = new double[D];
			x[0] = 1 / double(N);
			
		    for (int k = 1; k < D; ++k)
		    {
		        x[k] = 0;
		    }
			
			double mean_x = 1 / (double(N) * double(D));
			
			int t = 0;
			
			double beta = 0;
			
			while (mean_x > 0 && mean_x < (N * D - 0.5) / double(N*D)) {
				++t;
				
				double *mean_x_loc = new double[D];
			    for (int k = 0; k < D; k+=1)
			    {
					double mean_x_loc_sel = x[k] / 5.0;
				    for (int l = 0; l < 4; l+=1)
					{
						mean_x_loc_sel += x[edgelist[k][l]] / 5.0;
				    }
					mean_x_loc[k] = mean_x_loc_sel;
			    }
				
				double mean_x_new = 0;
				double Hl = 0;
			    for (int k = 0; k < D; ++k)
			    {
					Hl += 2 * x[k] * (1 - x[k]) / double(D) ;
					
					double pn = (1 - m) * x[k] + m * mean_x_loc[k];
					double p = (1/2.0 + s * (pn - 1/2.0)) * pn / ((1/2.0 + s * (pn - 1/2.0)) * pn + (1/2.0 - s * (pn - 1/2.0)) * (1 - pn));

					binomial_distribution<int> distribution(N, p);
					x[k] = distribution(generator) / double(N);
					mean_x_new += x[k] / double(D);
			    }
				
				beta += Hl / (2 * mean_x * (1 - mean_x));
				//cout << mean_x_new << endl;
				mean_x = mean_x_new;
				
			}
							
			if (mean_x == 0) {
				t_sum[0] += t;
				fix_sum[0] += 1;
			}
			else{
				t_sum[1] += t;
				fix_sum[1] += 1;
				Fst += 1 - beta / t;
			}
			
		}
		
		file << "$" << "\t";
	    file << s << "\t";
		file << m << "\t";
		file << N << "\t";
		file << D << "\t";
		file << fix_sum[0] << "\t";
		file << fix_sum[1] << "\t";
		file << t_sum[0] << "\t";
		file << t_sum[1] / fix_sum[1] << "\t";
		file << Fst << endl;
		
    } 
	 
    file.close();
    return 1;
}
