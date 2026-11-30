%
% matlab.unittest automatic test code for
% bepic.spinfit.utils.assert_fitting_function_number_of_coefficients().
%
%
% Author: Erik P G Johansson, IRF, Uppsala, Sweden
%
classdef utils_assert_fitting_function_number_of_coefficients___UTEST < matlab.unittest.TestCase



  %#####################
  %#####################
  % CONSTANT PROPERTIES
  %#####################
  %#####################
  properties(Constant)
      FH_2 = @(C, x) (C(1)*x + C(2)*x^2);
      FH_3 = @(C, x) (C(1)*x + C(2)*x^2 + C(3)*x^3);
  end



  %#################
  %#################
  % TEST PARAMETERS
  %#################
  %#################
  % Technically, additional properties of testCase objects with cell array
  % default values. Test methods with arguments with the same name will be
  % called once for every element in the cell arrays.
  properties(TestParameter)
    NON_2_N_COEFF = {0, 1,    3, 4}
    NON_3_N_COEFF = {0, 1, 2,    4, 5}
  end



  %##############
  %##############
  % TEST METHODS
  %##############
  %##############
  methods(Test)



    function test_0(T)
      bepic.spinfit.utils.assert_fitting_function_number_of_coefficients(...
        T.FH_2, 2);
    end



    function test_1(T)
      bepic.spinfit.utils.assert_fitting_function_number_of_coefficients(...
        T.FH_3, 3);
    end



    function test_exc_0(T, NON_2_N_COEFF)
        T.assertError(...
            @() bepic.spinfit.utils.assert_fitting_function_number_of_coefficients(...
            T.FH_2, NON_2_N_COEFF), ...
            ?MException)
    end



    function test_exc_1(T, NON_3_N_COEFF)
        T.assertError(...
            @() bepic.spinfit.utils.assert_fitting_function_number_of_coefficients(...
            T.FH_3, NON_3_N_COEFF), ...
            ?MException)
    end



  end    % methods(Test)



end
