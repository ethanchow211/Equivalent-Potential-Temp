function [count, remainder] = divisionCount(number, divisor)
    % Initialize count
    count = 0;
    
    % Ensure divisor is not zero to prevent infinite loops
    if divisor == 0
        error('Divisor cannot be zero.');
    end
    
    % Count divisions while the number is perfectly divisible by the divisor
    while number ~= 0 && mod(number, divisor) == 0
        number = number / divisor;
        count = count + 1;
    end
    
    remainder = number;
end
