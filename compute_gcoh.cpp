#include <iostream>
#include <fstream>
#include <sstream>
#include <vector>
#include <string>
#include <cmath>
#include <complex>
#include <samplerate.h>
#include <Dense>
#include <fftw3.h>
#include <cassert>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

using namespace std;
using namespace Eigen;

typedef Matrix<double, Dynamic, Dynamic, RowMajor> MatrixXdR;


class SignalProcessor {
public:
    static MatrixXdR processSignal(const MatrixXdR& data, int srate, int ch1, int ch2, int resample_rate) {

        MatrixXdR data_proc(2, data.cols());
        data_proc.row(0) = data.row(ch1 - 1);
        data_proc.row(1) = data.row(ch2 - 1);

        if (resample_rate > 0 && resample_rate != srate) {
            data_proc = resampleSignal(data_proc, srate, resample_rate);
        }

        for (int i = 0; i < data_proc.rows(); ++i) {
            double mean_val = data_proc.row(i).mean();
            data_proc.row(i).array() -= mean_val;
        }
        return data_proc;
    }

private:
    static MatrixXdR resampleSignal(const MatrixXdR& data, int orig_rate, int new_rate) {
        double ratio = static_cast<double>(new_rate) / orig_rate;
        int new_samples = static_cast<int>(data.cols() * ratio);
        MatrixXdR resampled(data.rows(), new_samples);

        for (int i = 0; i < data.rows(); ++i) {
            vector<float> input(data.cols()), output(new_samples);
            for (int j = 0; j < data.cols(); ++j)
                input[j] = static_cast<float>(data(i, j));

            SRC_DATA src_data;
            src_data.data_in = input.data();
            src_data.input_frames = data.cols();
            src_data.data_out = output.data();
            src_data.output_frames = new_samples;
            src_data.src_ratio = ratio;
            src_data.end_of_input = 0;

            src_simple(&src_data, SRC_SINC_BEST_QUALITY, 1);

            for (int j = 0; j < new_samples; ++j)
                resampled(i, j) = static_cast<double>(output[j]);
        }
        return resampled;
    }
};

std::vector<double> makeHammingWindow(int N) {
    std::vector<double> window(N);
    for (int n = 0; n < N; ++n) {
        window[n] = 0.54 - 0.46 * std::cos((2.0 * M_PI * n) / (N - 1));
    }
    return window;
}


double computeGammaCoherence(const double* x, const double* y, int N, double srate,
    int segSize = 256, int segStep = 128)
{
    if (segSize > N) {
        // Not enough samples for one segment.
        return 0.0;
    }

    // Determine FFT size (next power of 2 >= segSize)
    int fftSize = 1;
    while (fftSize < segSize) {
        fftSize <<= 1;
    }

    // Hamming window for each Welch segment.
    std::vector<double> window = makeHammingWindow(segSize);


    std::vector<double> timeInX(fftSize, 0.0), timeInY(fftSize, 0.0);
    std::vector<fftw_complex> freqOutX(fftSize), freqOutY(fftSize);


    fftw_plan planX = fftw_plan_dft_r2c_1d(
        fftSize,
        timeInX.data(),
        reinterpret_cast<fftw_complex*>(freqOutX.data()),
        FFTW_MEASURE
    );
    fftw_plan planY = fftw_plan_dft_r2c_1d(
        fftSize,
        timeInY.data(),
        reinterpret_cast<fftw_complex*>(freqOutY.data()),
        FFTW_MEASURE
    );

    int halfSize = fftSize / 2 + 1;
    std::vector<double> Pxx(halfSize, 0.0);
    std::vector<double> Pyy(halfSize, 0.0);
    std::vector<std::complex<double>> Pxy(halfSize, { 0.0, 0.0 });

    int segCount = 0;


    for (int start = 0; start + segSize <= N; start += segStep) {

        double meanX = 0.0, meanY = 0.0;
        for (int i = 0; i < segSize; ++i) {
            meanX += x[start + i];
            meanY += y[start + i];
        }
        meanX /= segSize;
        meanY /= segSize;


        for (int i = 0; i < segSize; ++i) {
            double sampleX = x[start + i] - meanX;
            double sampleY = y[start + i] - meanY;
            timeInX[i] = sampleX * window[i];
            timeInY[i] = sampleY * window[i];
        }

        for (int i = segSize; i < fftSize; ++i) {
            timeInX[i] = 0.0;
            timeInY[i] = 0.0;
        }

        fftw_execute(planX);
        fftw_execute(planY);

        for (int k = 0; k < halfSize; ++k) {
            std::complex<double> X(freqOutX[k][0], freqOutX[k][1]);
            std::complex<double> Y(freqOutY[k][0], freqOutY[k][1]);
            Pxx[k] += std::norm(X);
            Pyy[k] += std::norm(Y);
            Pxy[k] += X * std::conj(Y);
        }
        segCount++;
    }

    if (segCount == 0) {
        fftw_destroy_plan(planX);
        fftw_destroy_plan(planY);
        return 0.0;
    }

    for (int k = 0; k < halfSize; ++k) {
        Pxx[k] /= segCount;
        Pyy[k] /= segCount;
        Pxy[k] /= static_cast<double>(segCount);
    }


    std::vector<double> coh(halfSize, 0.0);
    for (int k = 0; k < halfSize; ++k) {
        double denom = Pxx[k] * Pyy[k];
        if (denom > 1e-15) {
            double mscoh = std::norm(Pxy[k]) / denom; 
            coh[k] = std::sqrt(mscoh); 
        }
        else {
            coh[k] = 0.0;
        }
    }

    double freqResolution = srate / static_cast<double>(fftSize);
    double sumCoh = 0.0;
    int countBins = 0;
    for (int k = 0; k < halfSize; ++k) {
        double freq = k * freqResolution;
        if (freq >= 30.0 && freq <= 50.0) {
            sumCoh += coh[k];
            countBins++;
        }
    }
    double gammaCoherence = (countBins > 0) ? (sumCoh / countBins) : 0.0;

    fftw_destroy_plan(planX);
    fftw_destroy_plan(planY);

    return gammaCoherence;
}

std::vector<std::vector<double>> readCSV(const std::string& filename, int numRows, int numCols) {
    std::vector<std::vector<double>> data(numRows, std::vector<double>(numCols, 0.0));
    std::ifstream infile(filename);
    if (!infile.is_open()) {
        std::cerr << "Cannot open file: " << filename << std::endl;
        return data;
    }
    std::string line;
    int actualRowsRead = 0;
    int totalDataPointsRead = 0;
    while (std::getline(infile, line) && actualRowsRead < numRows) {
        std::stringstream ss(line);
        std::string cell;
        int actualColsReadThisRow = 0;
        while (std::getline(ss, cell, ',') && actualColsReadThisRow < numCols) {
            data[actualRowsRead][actualColsReadThisRow] = std::stod(cell);
            actualColsReadThisRow++;
            totalDataPointsRead++;
        }
        actualRowsRead++;
    }
    infile.close();
    std::cout << "Finished reading file: " << filename << "\n";
    std::cout << "  Expected: up to " << numRows << " rows, " << numCols << " cols\n";
    std::cout << "  Actually read: " << actualRowsRead << " rows. Total data points: " << totalDataPointsRead << "\n";
    return data;
}

void writeCoherenceToCSV(const std::string& filename, const std::vector<double>& coherenceValues) {
    std::ofstream outFile(filename);
    if (!outFile.is_open()) {
        std::cerr << "Cannot open output file: " << filename << std::endl;
        return;
    }
    for (size_t i = 0; i < coherenceValues.size(); ++i) {
        outFile << coherenceValues[i] << "\n";
    }
    outFile.close();
    std::cout << "Coherence values saved to " << filename << std::endl;
}


int main() {
    int srate = 500;
    int numChannels = 30;
    int totalTimeSec = 5 * 60;               
    int totalSamples = srate * totalTimeSec; 
    int ch1 = 7;
    int ch2 = 9;

   
    int windowSizeSec = 3;
    int windowSize = windowSizeSec * srate;  
    int windowShift = 500;                   


    int welchSegSize = 256; 
    int welchSegStep = 128;  

    std::string filenameIn = "C:\\Users\\16927\\Downloads\\test_demo_EEG.csv";
    std::vector<std::vector<double>> dataVec = readCSV(filenameIn, numChannels, totalSamples);


    MatrixXdR data(numChannels, totalSamples);
    for (int i = 0; i < numChannels; ++i) {
        for (int j = 0; j < totalSamples; ++j) {
            data(i, j) = dataVec[i][j];
        }
    }


    MatrixXdR processed = SignalProcessor::processSignal(data, srate, ch1, ch2, 0);

    std::vector<double> allGammaCoherences;

    for (int start = 0; start + windowSize <= totalSamples; start += windowShift) {
        Eigen::VectorXd x = processed.row(0).segment(start, windowSize);
        Eigen::VectorXd y = processed.row(1).segment(start, windowSize);

        double gammaCoh = computeGammaCoherence(x.data(), y.data(), windowSize, srate,
            welchSegSize, welchSegStep);
        allGammaCoherences.push_back(gammaCoh);
    }

    std::string filenameOut = "output.csv";
    writeCoherenceToCSV(filenameOut, allGammaCoherences);

    for (size_t i = 0; i < allGammaCoherences.size(); ++i) {
        cout << "Window #" << i << ", Gamma Coherence = " << allGammaCoherences[i] << endl;
    }

    return 0;
}
