// onl_sigproc.cpp : This file contains the 'main' function. Program execution begins and ends there.
//

#include <iostream>
#include <vector>
#include <Eigen/Dense>
#include <samplerate.h> // Ensure you have libsamplerate installed

using namespace Eigen;
using namespace std;

typedef Matrix<double, Dynamic, Dynamic, RowMajor> MatrixXdR;

class SignalProcessor {
public:
    static MatrixXdR processSignal(const MatrixXdR& data, int srate, int ch1, int ch2, int resample_rate) {
        // Select channels
        MatrixXdR data_proc(2, data.cols());
        data_proc.row(0) = data.row(ch1 - 1);
        data_proc.row(1) = data.row(ch2 - 1);

        // Resampling if necessary
        if (resample_rate > 0 && resample_rate != srate) {
            data_proc = resampleSignal(data_proc, srate, resample_rate);
        }

        // Mean removal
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
            for (int j = 0; j < data.cols(); ++j) input[j] = static_cast<float>(data(i, j));

            SRC_DATA src_data;
            src_data.data_in = input.data();
            src_data.input_frames = data.cols();
            src_data.data_out = output.data();
            src_data.output_frames = new_samples;
            src_data.src_ratio = ratio;
            src_data.end_of_input = 0;

            src_simple(&src_data, SRC_SINC_BEST_QUALITY, 1);

            for (int j = 0; j < new_samples; ++j) resampled(i, j) = static_cast<double>(output[j]);
        }
        return resampled;
    }
};

int main() {
    int srate = 500;
    int resample_rate = 250;
    MatrixXdR data = MatrixXdR::Random(30, 2500); // Example random data

    MatrixXdR processed_data = SignalProcessor::processSignal(data, srate, 1, 2, resample_rate);
    cout << "Processed Data Size: " << processed_data.rows() << " x " << processed_data.cols() << endl;

    return 0;
}
